//! Indexed FASTA access by local window.

use std::collections::HashMap;
use std::fs::File;
use std::os::unix::fs::FileExt;
use std::path::Path;

pub struct Fasta {
    file: File,
    index: HashMap<String, (u64, u64, u64, u64)>,
}

impl Fasta {
    pub fn open(path: impl AsRef<Path>) -> std::io::Result<Self> {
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
        Ok(Self { file: File::open(path)?, index })
    }

    pub fn has_contig(&self, contig: &str) -> bool {
        self.index.contains_key(contig)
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
        if self.file.read_exact_at(&mut raw, byte(start)).is_err() {
            return Vec::new();
        }
        raw.retain(|b| !matches!(b, b'\n' | b'\r'));
        raw.make_ascii_uppercase();
        raw
    }
}
