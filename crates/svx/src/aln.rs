//! Unified indexed BAM / CRAM reader built on noodles.

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::path::Path;

use noodles_bam as bam;
use noodles_bgzf as bgzf;
use noodles_core::region::Interval;
use noodles_core::Region;
use noodles_cram as cram;
use noodles_fasta as nfasta;
use noodles_sam as sam;
use noodles_sam::alignment::record::cigar::op::Kind as CigarKind;
use noodles_sam::alignment::record::data::field::{Tag, Value};
use noodles_sam::alignment::Record as SamRecord;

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

fn crai_record_intersects(
    rec: &cram::crai::Record,
    ref_id: usize,
    interval: Interval,
) -> bool {
    if rec.reference_sequence_id() != Some(ref_id) {
        return false;
    }
    if interval.start().is_none() && interval.end().is_none() {
        return true;
    }
    let Some(start) = rec.alignment_start() else {
        return false;
    };
    let span = rec.alignment_span();
    if span == 0 {
        return false;
    }
    let Some(end) = start.checked_add(span - 1) else {
        return false;
    };
    interval.intersects((start..=end).into())
}

fn cram_record_intersects(
    rec: &cram::Record<'_>,
    header: &sam::Header,
    ref_id: usize,
    interval: Interval,
) -> io::Result<bool> {
    let Some(id) = rec.reference_sequence_id(header).transpose()? else {
        return Ok(false);
    };
    if id != ref_id {
        return Ok(false);
    }
    if interval.start().is_none() && interval.end().is_none() {
        return Ok(true);
    }
    let Some(start) = rec.alignment_start().transpose()? else {
        return Ok(false);
    };
    let Some(end) = rec.alignment_end().transpose()? else {
        return Ok(false);
    };
    Ok(interval.intersects((start..=end).into()))
}

fn build_ref_repo(reference: &Path) -> io::Result<RefRepo> {
    let fa_reader = nfasta::io::indexed_reader::Builder::default().build_from_path(reference)?;
    let adapter = nfasta::repository::adapters::IndexedReader::new(fa_reader);
    Ok(nfasta::Repository::new(adapter))
}

fn crai_contig_slices(
    index: &noodles_cram::crai::Index,
    tid: usize,
    reg_start: i64,
    reg_end: i64,
) -> Vec<(i64, i64, i64, u64)> {
    let mut slices = Vec::new();
    for rec in index {
        if rec.reference_sequence_id() != Some(tid) {
            continue;
        }
        let Some(st) = rec.alignment_start() else {
            continue;
        };
        let span = rec.alignment_span() as i64;
        if span <= 0 {
            continue;
        }
        let lo = usize::from(st) as i64 - 1;
        let hi = lo + span;
        if hi <= reg_start || lo >= reg_end {
            continue;
        }
        slices.push((lo, hi, span, rec.offset()));
    }
    slices
}

impl AlnReader {
    /// Build a single thread-safe, caching FASTA repository for CRAM inputs so worker threads
    /// share decoded contig sequences instead of caching one copy per thread.
    pub fn open_shared_repo(path: &Path, reference: &Path) -> io::Result<Option<RefRepo>> {
        if !is_cram(path)? {
            return Ok(None);
        }
        Ok(Some(build_ref_repo(reference)?))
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

    /// Open `path` as BAM or CRAM, reusing `shared_repo` when `path` is CRAM (or creating one
    /// from `reference` if `shared_repo` is `None`). Safe for mixed BAM/CRAM tumor-normal pairs.
    pub fn open_with_shared_repo(
        path: &Path,
        shared_repo: Option<RefRepo>,
        reference: &Path,
    ) -> io::Result<Self> {
        if is_cram(path)? {
            let repo = match shared_repo {
                Some(r) => r,
                None => build_ref_repo(reference)?,
            };
            Self::open_with_repo(path, Some(repo))
        } else {
            Self::open_with_repo(path, None)
        }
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
            Self::Cram(r) => {
                let Some(ref_id) = header.reference_sequences().get_index_of(region.name()) else {
                    return Ok(false);
                };
                Ok(r.index()
                    .iter()
                    .any(|rec| crai_record_intersects(rec, ref_id, region.interval())))
            }
        }
    }

    /// Build CRAM-index-aware `(start, end)` chunks aligned to the `chunk_size` grid:
    /// - Skips empty chunks that intersect no `.crai` slice (e.g. acrocentric p-arms / gaps).
    /// - Coalesces consecutive chunks that intersect only the same giant sparse `.crai` slice
    ///   (`alignment_span > 2 * chunk_size`, common in panel/targeted CRAMs) so that slice and
    ///   its reference MD5 are decoded once instead of hundreds of times.
    /// - Returns identical `(start, end)` chunks on dense WGS CRAMs.
    pub fn cram_chunks(
        &self,
        tid: usize,
        reg_start: i64,
        reg_end: i64,
        chunk_size: i64,
        pad: i64,
    ) -> Option<Vec<(i64, i64)>> {
        let Self::Cram(r) = self else {
            return None;
        };
        let giant_thresh = 2 * chunk_size;
        let mut slices: Vec<(i64, i64, u64, bool)> = crai_contig_slices(r.index(), tid, reg_start, reg_end)
            .into_iter()
            .map(|(lo, hi, span, off)| (lo, hi, off, span > giant_thresh))
            .collect();
        if slices.is_empty() {
            return Some(Vec::new());
        }
        slices.sort_unstable_by_key(|&(lo, hi, off, _)| (lo, hi, off));

        // Walk the standard `chunk_size` grid, keeping only chunks that overlap at least one slice,
        // and recording the sole giant-slice offset when a chunk overlaps ONLY a single giant slice.
        let mut chunks: Vec<(i64, i64)> = Vec::new();
        let mut prev_giant: Option<u64> = None;
        let mut s = reg_start;
        let mut first_idx = 0usize;
        while s < reg_end {
            let e = (s + chunk_size).min(reg_end);
            let qlo = (s - pad).max(0);
            let qhi = e + pad;
            while first_idx < slices.len() && slices[first_idx].1 <= qlo {
                first_idx += 1;
            }
            let mut hit_any = false;
            let mut only_giant: Option<u64> = None;
            let mut mixed = false;
            for &(lo, hi, off, is_giant) in &slices[first_idx..] {
                if lo >= qhi {
                    break;
                }
                if hi <= qlo {
                    continue;
                }
                hit_any = true;
                if is_giant {
                    match only_giant {
                        None => only_giant = Some(off),
                        Some(prev_off) if prev_off == off => {}
                        Some(_) => mixed = true,
                    }
                } else {
                    mixed = true;
                }
            }
            if hit_any {
                let sole_giant = if !mixed { only_giant } else { None };
                if let (Some(g), Some(pg), Some(last)) = (sole_giant, prev_giant, chunks.last_mut())
                    && g == pg
                    && last.1 == s
                {
                    last.1 = e;
                } else {
                    chunks.push((s, e));
                    prev_giant = sole_giant;
                }
            } else {
                prev_giant = None;
            }
            s = e;
        }
        Some(chunks)
    }

    /// For sparse/panel CRAMs (any `.crai` slice wider than `2 * chunk_size`, or normal-slice
    /// coverage below 30% of the region), return up to `max_wins` 4 kb windows anchored on normal
    /// `.crai` slices so `sample_bam_stats` avoids empty gaps and giant-slice MD5 recomputation.
    /// Returns `None` for BAM or dense WGS CRAMs.
    pub fn cram_sparse_sample_windows(
        &self,
        tid: usize,
        reg_start: i64,
        reg_end: i64,
        win_len: i64,
        max_wins: usize,
        chunk_size: i64,
    ) -> Option<Vec<(i64, i64)>> {
        let Self::Cram(r) = self else {
            return None;
        };
        let giant_thresh = 2 * chunk_size;
        let mut normal_slices: Vec<(i64, i64)> = Vec::new();
        let mut giant_slices: Vec<(i64, i64)> = Vec::new();
        let mut normal_cov = 0i64;
        for (raw_lo, raw_hi, span, _) in crai_contig_slices(r.index(), tid, reg_start, reg_end) {
            let lo = raw_lo.max(reg_start);
            let hi = raw_hi.min(reg_end);
            if hi <= lo {
                continue;
            }
            if span > giant_thresh {
                giant_slices.push((lo, hi));
            } else {
                normal_cov += hi - lo;
                normal_slices.push((lo, hi));
            }
        }
        let total_span = (reg_end - reg_start).max(1);
        let is_sparse = !giant_slices.is_empty() || normal_cov * 10 < total_span * 3;
        if !is_sparse {
            return None;
        }
        let mut pool = if !normal_slices.is_empty() {
            normal_slices
        } else {
            giant_slices
        };
        if pool.is_empty() {
            return Some(Vec::new());
        }
        pool.sort_unstable_by_key(|&(lo, hi)| (lo, hi));
        let n = max_wins.min(pool.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let idx = if n == 1 {
                0
            } else {
                (i * (pool.len() - 1)) / (n - 1)
            };
            let (lo, hi) = pool[idx];
            let ws = lo;
            let we = (ws + win_len).min(hi).min(reg_end);
            if we > ws {
                out.push((ws, we));
            }
        }
        Some(out)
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
                let mut query = r.query(header, region)?;
                let mut rec = bam::Record::default();
                while query.read_record(&mut rec)? != 0 {
                    f(&rec)?;
                }
            }
            Self::Cram(r) => {
                let ref_id = header
                    .reference_sequences()
                    .get_index_of(region.name())
                    .ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("reference sequence not found in CRAM header: {}", region.name()),
                        )
                    })?;
                let interval = region.interval();
                let mut offsets: Vec<u64> = Vec::new();
                for rec in r.index() {
                    if crai_record_intersects(rec, ref_id, interval) {
                        let off = rec.offset();
                        if offsets.last() != Some(&off) {
                            offsets.push(off);
                        }
                    }
                }
                if offsets.is_empty() {
                    return Ok(());
                }
                let repo = r.reference_sequence_repository().clone();
                let mut container = cram::io::reader::Container::default();
                for off in offsets {
                    r.get_mut().seek(SeekFrom::Start(off))?;
                    if r.read_container(&mut container)? == 0 {
                        break;
                    }
                    let compression_header = container.compression_header()?;
                    for slice_res in container.slices() {
                        let slice = slice_res?;
                        let (core_data_src, external_data_srcs) = slice.decode_blocks()?;
                        let records = slice.records(
                            repo.clone(),
                            header,
                            &compression_header,
                            &core_data_src,
                            &external_data_srcs,
                        )?;
                        for rec in &records {
                            if cram_record_intersects(rec, header, ref_id, interval)? {
                                f(rec)?;
                            }
                        }
                    }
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

/// Parse a 1-based inclusive genomic region `"chrom:lo_1based-hi_1based"` for noodles queries.
pub fn make_region(chrom: &str, lo_1based: i64, hi_1based: i64) -> io::Result<Region> {
    format!("{chrom}:{lo_1based}-{hi_1based}")
        .parse()
        .map_err(|e| io::Error::other(format!("{e:?}")))
}

/// Leading and trailing soft-clip lengths from CIGAR operations (allowing a flanking hard clip).
pub fn edge_soft_clips(ops: &[(u8, u32)]) -> (u32, u32) {
    let mut left = 0u32;
    for &(op, len) in ops {
        match op {
            b'H' => continue,
            b'S' => {
                left = len;
                break;
            }
            _ => break,
        }
    }
    let mut right = 0u32;
    for &(op, len) in ops.iter().rev() {
        match op {
            b'H' => continue,
            b'S' => {
                right = len;
                break;
            }
            _ => break,
        }
    }
    (left, right)
}

/// [`edge_soft_clips`] as `[left, right]`, saturated to `u16`.
pub fn edge_soft_clips_u16(ops: &[(u8, u32)]) -> [u16; 2] {
    let (l, r) = edge_soft_clips(ops);
    [l.min(u32::from(u16::MAX)) as u16, r.min(u32::from(u16::MAX)) as u16]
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
