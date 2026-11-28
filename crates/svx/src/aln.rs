//! Unified indexed BAM / CRAM reader built on noodles.

use std::fs::File;
use std::io::{self, Read};
use std::path::Path;

use noodles_bam as bam;
use noodles_bgzf as bgzf;
use noodles_core::Region;
use noodles_cram as cram;
use noodles_fasta as nfasta;
use noodles_sam as sam;
use noodles_sam::alignment::record::cigar::op::Kind as CigarKind;
use noodles_sam::alignment::record::data::field::{Tag, Value};

pub type RefRepo = nfasta::Repository;

pub enum AlnReader {
    Bam(bam::io::IndexedReader<bgzf::io::Reader<File>>),
    Cram(cram::io::IndexedReader<File>),
}

fn is_cram(path: &Path) -> io::Result<bool> {
    let mut magic = [0u8; 4];
    let mut f = File::open(path)?;
    let n = f.read(&mut magic)?;
    if n == 4 && &magic == b"CRAM" {
        return Ok(true);
    }
    Ok(path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("cram")))
}

impl AlnReader {
    /// Build a single thread-safe, caching FASTA repository for CRAM inputs so worker threads
    /// share decoded contig sequences instead of caching one copy per thread.
    pub fn open_shared_repo(path: &Path, reference: &Path) -> io::Result<Option<RefRepo>> {
        if !is_cram(path)? {
            return Ok(None);
        }
        let fa_reader = nfasta::io::indexed_reader::Builder::default()
            .build_from_path(reference)?;
        let adapter = nfasta::repository::adapters::IndexedReader::new(fa_reader);
        Ok(Some(nfasta::Repository::new(adapter)))
    }

    pub fn open_with_repo(path: &Path, repo: Option<RefRepo>) -> io::Result<Self> {
        if let Some(repo) = repo {
            let reader = cram::io::indexed_reader::Builder::default()
                .set_reference_sequence_repository(repo)
                .build_from_path(path)?;
            Ok(Self::Cram(reader))
        } else {
            let reader = bam::io::indexed_reader::Builder::default().build_from_path(path)?;
            Ok(Self::Bam(reader))
        }
    }

    pub fn open(path: &Path, reference: &Path) -> io::Result<Self> {
        let repo = Self::open_shared_repo(path, reference)?;
        Self::open_with_repo(path, repo)
    }

    pub fn is_cram(&self) -> bool {
        matches!(self, Self::Cram(_))
    }

    pub fn read_header(&mut self) -> io::Result<sam::Header> {
        match self {
            Self::Bam(r) => r.read_header(),
            Self::Cram(r) => r.read_header(),
        }
    }

    pub fn has_records(&mut self, header: &sam::Header, region: &Region) -> io::Result<bool> {
        match self {
            Self::Bam(r) => Ok(r.query(header, region)?.records().next().is_some()),
            Self::Cram(r) => Ok(r.query(header, region)?.records().next().is_some()),
        }
    }

    pub fn query_each<F>(
        &mut self,
        header: &sam::Header,
        region: &Region,
        mut f: F,
    ) -> io::Result<()>
    where
        F: FnMut(&dyn sam::alignment::Record) -> io::Result<()>,
    {
        match self {
            Self::Bam(r) => {
                for rec in r.query(header, region)?.records() {
                    let rec = rec?;
                    f(&rec)?;
                }
            }
            Self::Cram(r) => {
                for rec in r.query(header, region)?.records() {
                    let rec = rec?;
                    f(&rec)?;
                }
            }
        }
        Ok(())
    }
}

pub fn cigar_ops(rec: &dyn sam::alignment::Record) -> io::Result<Vec<(u8, u32)>> {
    let cigar = rec.cigar();
    let mut ops = Vec::with_capacity(cigar.len());
    for op in cigar.iter() {
        let op = op?;
        let code = match op.kind() {
            CigarKind::Match => b'M',
            CigarKind::Insertion => b'I',
            CigarKind::Deletion => b'D',
            CigarKind::Skip => b'N',
            CigarKind::SoftClip => b'S',
            CigarKind::HardClip => b'H',
            CigarKind::Pad => b'P',
            CigarKind::SequenceMatch => b'=',
            CigarKind::SequenceMismatch => b'X',
        };
        ops.push((code, op.len() as u32));
    }
    Ok(ops)
}

pub fn edit_distance(rec: &dyn sam::alignment::Record) -> io::Result<Option<i64>> {
    let data = rec.data();
    match data.get(&Tag::EDIT_DISTANCE) {
        Some(Ok(v)) => Ok(v.as_int()),
        Some(Err(e)) => Err(e),
        None => Ok(None),
    }
}

/// Compute SAM-spec edit distance (`NM`) directly from alignment CIGAR, read bases, and
/// reference slice covering `[ref_lo, ref_lo + ref_slice.len())`. Used for CRAM records,
/// which omit redundant `NM` tags by specification and derive differences from the reference.
pub fn compute_nm(pos: i64, ops: &[(u8, u32)], seq: &[u8], ref_slice: &[u8], ref_lo: i64) -> i64 {
    let mut nm = 0i64;
    let mut r = pos;
    let mut q = 0usize;
    for &(op, len) in ops {
        let n = len as usize;
        match op {
            b'M' | b'=' | b'X' => {
                for i in 0..n {
                    let qb = seq.get(q + i).copied().unwrap_or(b'N');
                    let ri = r + i as i64 - ref_lo;
                    let rb = if ri >= 0 {
                        ref_slice.get(ri as usize).copied().unwrap_or(b'N')
                    } else {
                        b'N'
                    };
                    if qb != rb {
                        nm += 1;
                    }
                }
                r += n as i64;
                q += n;
            }
            b'I' => {
                nm += n as i64;
                q += n;
            }
            b'D' => {
                nm += n as i64;
                r += n as i64;
            }
            b'N' => r += n as i64,
            b'S' => q += n,
            _ => {}
        }
    }
    nm
}

pub fn sa_tag(rec: &dyn sam::alignment::Record) -> io::Result<Option<String>> {
    let data = rec.data();
    match data.get(&Tag::OTHER_ALIGNMENTS) {
        Some(Ok(Value::String(s))) => Ok(Some(s.to_string())),
        Some(Ok(_)) => Ok(None),
        Some(Err(e)) => Err(e),
        None => Ok(None),
    }
}
