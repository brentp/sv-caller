//! Reference access.

use std::collections::HashMap;
use std::fs::File;
use std::os::unix::fs::FileExt;
use std::path::Path;

use crate::error::{Error, Result};

/// Reference bases by contig name. Callers fetch only local windows.
pub trait RefSource: Sync {
    /// Uppercase bases of `[start, end)`, clipped to the contig.
    fn fetch(&self, contig: &str, start: u64, end: u64) -> Result<Vec<u8>>;
}

/// An indexed FASTA on disk.
pub struct Fasta {
    file: File,
    index: HashMap<String, (u64, u64, u64, u64)>,
}

impl Fasta {
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        let name = path.display().to_string();
        let fai_path = format!("{name}.fai");
        let fai = std::fs::read_to_string(&fai_path).map_err(|e| Error::Io(fai_path.clone(), e))?;
        let mut index = HashMap::new();
        for line in fai.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            let num = |i: usize| f.get(i).and_then(|v| v.parse::<u64>().ok());
            let (Some(len), Some(off), Some(bases), Some(width)) = (num(1), num(2), num(3), num(4))
            else {
                return Err(Error::Invalid(format!("bad .fai line: {line}")));
            };
            index.insert(f[0].to_owned(), (len, off, bases, width));
        }
        Ok(Self {
            file: File::open(path).map_err(|e| Error::Io(name, e))?,
            index,
        })
    }
}

impl RefSource for Fasta {
    fn fetch(&self, contig: &str, start: u64, end: u64) -> Result<Vec<u8>> {
        let &(len, off, bases, width) = self
            .index
            .get(contig)
            .ok_or_else(|| Error::Invalid(format!("{contig} is not in the reference")))?;
        let end = end.min(len);
        if start >= end {
            return Ok(Vec::new());
        }
        let byte = |p: u64| off + p / bases * width + p % bases;
        let mut raw = vec![0u8; (byte(end - 1) + 1 - byte(start)) as usize];
        self.file
            .read_exact_at(&mut raw, byte(start))
            .map_err(|e| Error::Io(contig.to_owned(), e))?;
        raw.retain(|b| !matches!(b, b'\n' | b'\r'));
        raw.make_ascii_uppercase();
        Ok(raw)
    }
}

/// An in-memory reference, for tests.
#[derive(Debug, Default, Clone)]
pub struct MemoryRef(pub HashMap<String, Vec<u8>>);

impl RefSource for MemoryRef {
    fn fetch(&self, contig: &str, start: u64, end: u64) -> Result<Vec<u8>> {
        let seq = self
            .0
            .get(contig)
            .ok_or_else(|| Error::Invalid(format!("{contig} is not in the reference")))?;
        let end = (end as usize).min(seq.len());
        let start = (start as usize).min(end);
        Ok(seq[start..end].to_ascii_uppercase())
    }
}
