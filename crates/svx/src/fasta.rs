//! Indexed FASTA access by local window (uncompressed and BGZF-compressed with `.gzi`).

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

use noodles_bgzf as bgzf;

enum Source {
    Plain(File),
    Bgzf {
        path: PathBuf,
        gzi: bgzf::gzi::Index,
        pool: Mutex<Vec<bgzf::io::IndexedReader<File>>>,
    },
}

pub struct Fasta {
    source: Source,
    index: HashMap<String, (u64, u64, u64, u64)>,
}

fn has_gzip_magic(file: &mut File) -> io::Result<bool> {
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    file.seek(SeekFrom::Start(0))?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

impl Fasta {
    pub fn open(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        let fai = std::fs::read_to_string(format!("{}.fai", path.display()))?;
        let mut index = HashMap::new();
        for line in fai.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            let num = |i: usize| f.get(i).and_then(|v| v.parse::<u64>().ok());
            if let (Some(len), Some(off), Some(bases), Some(width)) = (num(1), num(2), num(3), num(4)) {
                index.insert(f[0].to_owned(), (len, off, bases, width));
            }
        }
        let mut file = File::open(path)?;
        let source = if has_gzip_magic(&mut file)? {
            let gzi_path = PathBuf::from(format!("{}.gzi", path.display()));
            if !gzi_path.exists() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "compressed FASTA {} requires a BGZF .gzi index ({} not found); \
                         compress with bgzip and run `samtools faidx`, or decompress it",
                        path.display(),
                        gzi_path.display()
                    ),
                ));
            }
            let gzi = bgzf::gzi::fs::read(&gzi_path)?;
            let mut probe = bgzf::io::IndexedReader::new(file, gzi.clone());
            // Validate BGZF framing immediately so plain gzip with a stale .gzi fails loudly.
            let mut byte = [0u8; 1];
            probe.seek(SeekFrom::Start(0))?;
            probe.read(&mut byte).map_err(|e| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "failed to decode {} as BGZF (plain gzip is not supported; use bgzip): {e}",
                        path.display()
                    ),
                )
            })?;
            Source::Bgzf {
                path: path.to_path_buf(),
                gzi,
                pool: Mutex::new(vec![probe]),
            }
        } else {
            Source::Plain(file)
        };
        Ok(Self { source, index })
    }

    pub fn has_contig(&self, contig: &str) -> bool {
        self.index.contains_key(contig)
    }

    fn read_raw_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<()> {
        match &self.source {
            Source::Plain(file) => file.read_exact_at(buf, offset),
            Source::Bgzf { path, gzi, pool } => {
                let mut reader = match pool.lock().unwrap_or_else(|e| e.into_inner()).pop() {
                    Some(r) => r,
                    None => bgzf::io::IndexedReader::new(File::open(path)?, gzi.clone()),
                };
                let res = reader
                    .seek(SeekFrom::Start(offset))
                    .and_then(|_| reader.read_exact(buf));
                pool.lock().unwrap_or_else(|e| e.into_inner()).push(reader);
                res
            }
        }
    }

    /// Uppercase bases of `[start, end)`, clipped to the contig. Empty for unknown contigs.
    pub fn fetch(&self, contig: &str, start: i64, end: i64) -> Vec<u8> {
        let Some(&(len, off, bases, width)) = self.index.get(contig) else {
            return Vec::new();
        };
        let start = start.max(0) as u64;
        let end = (end.max(0) as u64).min(len);
        if start >= end {
            return Vec::new();
        }
        let byte = |p: u64| off + p / bases * width + p % bases;
        let mut raw = vec![0u8; (byte(end - 1) + 1 - byte(start)) as usize];
        if self.read_raw_at(byte(start), &mut raw).is_err() {
            return Vec::new();
        }
        raw.retain(|b| !matches!(b, b'\n' | b'\r'));
        raw.make_ascii_uppercase();
        raw
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn tmp_dir(tag: &str) -> PathBuf {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!("svx_fasta_{tag}_{}_{nanos}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn plain_and_bgzf_fasta_fetch_identically() {
        let dir = tmp_dir("bgzf");
        let content = b">chr1\nacgtACGTnn\nTTGGCCAAtt\n>chr2\nGGGGCCCC\n";
        let fai = "chr1\t20\t6\t10\t11\nchr2\t8\t34\t8\t9\n";

        let plain_path = dir.join("ref.fa");
        std::fs::write(&plain_path, content).unwrap();
        std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();

        let bgz_path = dir.join("ref.fa.gz");
        {
            let f = File::create(&bgz_path).unwrap();
            let mut w = bgzf::io::Writer::new(f);
            // Force two separate BGZF blocks so multi-block .gzi seeking is exercised.
            w.write_all(&content[..17]).unwrap();
            w.flush().unwrap();
            let vpos = w.virtual_position();
            let gzi = bgzf::gzi::Index::from(vec![(vpos.compressed(), 17)]);
            w.write_all(&content[17..]).unwrap();
            w.finish().unwrap();
            bgzf::gzi::fs::write(dir.join("ref.fa.gz.gzi"), &gzi).unwrap();
        }
        std::fs::write(dir.join("ref.fa.gz.fai"), fai).unwrap();

        let plain = Fasta::open(&plain_path).unwrap();
        let bgzf_fa = Fasta::open(&bgz_path).unwrap();

        for (c, s, e) in [
            ("chr1", 0, 20),
            ("chr1", 4, 15),
            ("chr1", 10, 20),
            ("chr2", 0, 8),
            ("chr2", 2, 6),
            ("missing", 0, 5),
        ] {
            assert_eq!(plain.fetch(c, s, e), bgzf_fa.fetch(c, s, e));
        }
        assert_eq!(bgzf_fa.fetch("chr1", 0, 20), b"ACGTACGTNNTTGGCCAATT");
        assert_eq!(bgzf_fa.fetch("chr2", 2, 6), b"GGCC");

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn compressed_fasta_without_gzi_errors() {
        let dir = tmp_dir("nogzi");
        let gz_path = dir.join("ref.fa.gz");
        // Write valid gzip magic bytes with a .fai but no .gzi.
        std::fs::write(&gz_path, [0x1f, 0x8b, 0x08, 0x00, 0x00]).unwrap();
        std::fs::write(dir.join("ref.fa.gz.fai"), "chr1\t10\t6\t10\t11\n").unwrap();

        let err = Fasta::open(&gz_path).err().expect("must reject .gz without .gzi");
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        assert!(err.to_string().contains(".gzi"));

        let _ = std::fs::remove_dir_all(&dir);
    }
}
