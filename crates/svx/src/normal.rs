//! Matched-normal somatic filtering using the exact phased tumor haplotype / junction /
//! overhang / discordant-pair models captured during tumor calling.

use std::path::Path;

use rustc_hash::{FxHashMap, FxHashSet};

use crate::aln::{self, AlnReader, RefRepo};
use crate::assemble::{self, AsmRead, RawRead};
use crate::call::{self, Call, Kind};
use crate::early::{self, EarlyConfig};
use crate::fasta::Fasta;
use crate::rearr::{self, MAX_INTRA_SPAN};
use crate::scan;
use crate::verify::{
    self, CallModelKey, NormalModel, OhPairJunctions, MAX_MISMATCHES,
};

struct NormSlice {
    reads: Vec<AsmRead>,
    disc_pairs: Vec<(i64, i64, i64, u64)>,
    rf_pairs: Vec<(i64, i64, u64)>,
    clip_frags: FxHashSet<u64>,
    disc_ins_fwd: FxHashSet<u64>,
    disc_ins_rev: FxHashSet<u64>,
}

fn count_clean_ref_frags(
    reads: &[AsmRead],
    at: i64,
    exclude: &FxHashSet<u64>,
    out: &mut FxHashSet<u64>,
) {
    for r in reads {
        if !exclude.contains(&r.frag)
            && r.bwa_clean_nm <= 3
            && r.pos <= at - 15
            && r.ref_end >= at + 15
        {
            out.insert(r.frag);
        }
    }
}

/// Score every passing tumor call against reads from `--normal-bam` using the exact same
/// haplotype / junction / overhang / discordant-pair models, annotating `NAD` and filtering
/// germline or shared-artifact variants as `Germline`.
#[allow(clippy::too_many_arguments)]
pub fn filter_calls_with_normal(
    calls: &mut [Call],
    normal_models: &FxHashMap<CallModelKey, NormalModel>,
    normal_bam: &Path,
    shared_repo: Option<&RefRepo>,
    chrom: &str,
    contig_len: i64,
    fasta: &Fasta,
    cfg: &EarlyConfig,
    costs: &[f64; 256],
) -> std::io::Result<()> {
    let mut reader = AlnReader::open_with_shared_repo(normal_bam, shared_repo.cloned(), &cfg.reference)?;
    let header = reader.read_header()?;
    let reach = (cfg.insert_median + 4.0 * cfg.insert_sigma) as i64;
    let mut nm_checked = 0usize;
    let mut nm_present = 0usize;

    let mut fetch_norm = |reader: &mut AlnReader, lo: i64, hi: i64| -> std::io::Result<NormSlice> {
        let q_lo = lo.max(0);
        let q_hi = hi.min(contig_len);
        if q_hi <= q_lo {
            return Ok(NormSlice {
                reads: Vec::new(),
                disc_pairs: Vec::new(),
                rf_pairs: Vec::new(),
                clip_frags: FxHashSet::default(),
                disc_ins_fwd: FxHashSet::default(),
                disc_ins_rev: FxHashSet::default(),
            });
        }
        let is_cram = reader.is_cram();
        let cram_ref_lo = (q_lo - 500).max(0);
        let cram_ref = if is_cram {
            fasta.fetch(chrom, cram_ref_lo, (q_hi + 500).min(contig_len))
        } else {
            Vec::new()
        };
        let region: noodles_core::Region = format!("{chrom}:{}-{}", q_lo + 1, q_hi)
            .parse()
            .map_err(|e| std::io::Error::other(format!("{e:?}")))?;
        let mut raw: Vec<RawRead> = Vec::new();
        let mut disc_pairs: Vec<(i64, i64, i64, u64)> = Vec::new();
        let mut rf_pairs: Vec<(i64, i64, u64)> = Vec::new();
        let mut clip_frags: FxHashSet<u64> = FxHashSet::default();
        let mut disc_ins_fwd: FxHashSet<u64> = FxHashSet::default();
        let mut disc_ins_rev: FxHashSet<u64> = FxHashSet::default();
        let mid_pos = (lo + hi) / 2;
        reader.query_each(&header, &region, |rec| {
            let Some(dec) = early::decode_primary_record(rec)? else {
                return Ok(());
            };
            let mut ref_end = dec.pos + dec.seq.len() as i64;
            let mut has_sv_clip = dec.unmapped;
            let mut max_clip = 0u32;
            let mut max_indel = 0u32;
            let mut clip_positions: Vec<i64> = Vec::new();
            let mut ops: Vec<(u8, u32)> = Vec::new();
            if !dec.unmapped {
                let mut r = dec.pos;
                ops = aln::cigar_ops(rec)?;
                for &(op, len) in &ops {
                    match op {
                        b'M' | b'=' | b'X' => r += i64::from(len),
                        b'D' | b'N' => {
                            if op == b'D' {
                                max_indel = max_indel.max(len);
                            }
                            r += i64::from(len);
                        }
                        b'I' => max_indel = max_indel.max(len),
                        b'S' => {
                            max_clip = max_clip.max(len);
                            if len >= 12 {
                                clip_positions.push(r);
                            }
                        }
                        _ => {}
                    }
                }
                ref_end = r;
                if max_clip >= 12 || max_indel >= 30 {
                    has_sv_clip = true;
                }
                let tlen = i64::from(dec.tlen);
                let mate_tid_opt = rec.mate_reference_sequence_id(&header).transpose()?;
                let same_chr = mate_tid_opt == rec.reference_sequence_id(&header).transpose()?;
                if dec.mapq >= 20 && dec.flags & scan::PAIRED != 0 {
                    let mate_unmapped = dec.flags & scan::MATE_UNMAPPED != 0;
                    if mate_unmapped || !same_chr || tlen.abs() > 5_000 {
                        let right_facing = dec.flags & scan::REVERSE == 0;
                        let anchor_p = if right_facing { ref_end } else { dec.pos };
                        if (anchor_p - mid_pos).abs() <= 400 {
                            clip_frags.insert(dec.frag);
                        }
                        if right_facing && anchor_p >= mid_pos - 450 && anchor_p <= mid_pos + 50 {
                            disc_ins_fwd.insert(dec.frag);
                        } else if !right_facing && anchor_p >= mid_pos - 50 && anchor_p <= mid_pos + 450 {
                            disc_ins_rev.insert(dec.frag);
                        }
                    }
                }
                if dec.mapq >= 20
                    && dec.flags & scan::PAIRED != 0
                    && dec.flags & scan::MATE_UNMAPPED == 0
                    && same_chr
                {
                    let mpos = rec
                        .mate_alignment_start()
                        .transpose()?
                        .map_or(0, |s| usize::from(s) as i64 - 1);
                    if dec.flags & scan::REVERSE == 0
                        && dec.flags & scan::MATE_REVERSE != 0
                        && tlen > (cfg.insert_median + 3.5 * cfg.insert_sigma) as i64
                        && tlen <= MAX_INTRA_SPAN
                    {
                        disc_pairs.push((ref_end, mpos, tlen, dec.frag));
                    } else if dec.flags & scan::REVERSE != 0
                        && dec.flags & scan::MATE_REVERSE == 0
                        && mpos > dec.pos + rearr::MIN_RF_SEP
                        && mpos - dec.pos <= MAX_INTRA_SPAN
                    {
                        rf_pairs.push((dec.pos, mpos, dec.frag));
                    }
                }
            }
            for cp in clip_positions {
                if (cp - mid_pos).abs() <= 40 {
                    clip_frags.insert(dec.frag);
                }
            }
            let nm_val = if !dec.unmapped {
                match aln::edit_distance(rec)? {
                    Some(n) => Some(n),
                    None if is_cram => Some(aln::compute_nm(dec.pos, &ops, &dec.seq, &cram_ref, cram_ref_lo)),
                    None => None,
                }
            } else {
                None
            };
            if !dec.unmapped && !is_cram && nm_checked < 200 {
                nm_checked += 1;
                if nm_val.is_some() {
                    nm_present += 1;
                }
            }
            let bwa_clean_nm: u8 = if !dec.unmapped && dec.mapq >= 20 && max_clip < 8 && max_indel < 12 {
                nm_val.map_or(255, |nm| nm.clamp(0, 254) as u8)
            } else {
                255
            };
            raw.push(RawRead {
                frag: dec.frag,
                name: dec.name,
                seq: dec.seq,
                qual: dec.qual,
                pos: dec.pos,
                ref_end,
                mapq: dec.mapq,
                flags: dec.flags,
                has_signal: has_sv_clip,
                has_left_clip: false,
                has_right_clip: false,
                has_indel: max_indel >= 5,
                unmapped: dec.unmapped,
                bwa_clean_nm,
                has_sv_clip,
                has_cigar_del: false,
                tlen: dec.tlen,
                mate_pos: -1,
                mate_same_chr: false,
                clip_len: max_clip.min(u32::from(u16::MAX)) as u16,
                left_clip_len: 0,
                right_clip_len: 0,
            });
            Ok(())
        })?;
        if !is_cram && nm_checked >= 20 && nm_present == 0 {
            return Err(std::io::Error::other(format!(
                "normal alignment file {} has no NM tags on mapped reads (checked {nm_checked} reads); svx requires NM tags (e.g. from bwa mem, minimap2, or `samtools calmd`)",
                normal_bam.display()
            )));
        }
        Ok(NormSlice {
            reads: assemble::build_verify_reads(&raw),
            disc_pairs,
            rf_pairs,
            clip_frags,
            disc_ins_fwd,
            disc_ins_rev,
        })
    };

    for c in calls.iter_mut() {
        if !c.filters.is_empty() {
            continue;
        }
        if matches!(c.kind, Kind::Inv | Kind::Dup) && !c.assembled {
            let (nr, na) = rearr::score_rearr_in_normal(
                &mut reader,
                &header,
                chrom,
                contig_len,
                c.start,
                chrom,
                contig_len,
                c.end,
                c.kind,
                None,
                reach,
            )?;
            call::apply_normal_filter(c, nr, na);
            continue;
        }

        let mut norm_alt: FxHashSet<u64> = FxHashSet::default();
        let mut norm_ref: FxHashSet<u64> = FxHashSet::default();
        let mut norm_ref_override: Option<u32> = None;

        if c.family.is_some() {
            let ns = fetch_norm(&mut reader, c.start - 250, c.start + 250)?;
            norm_alt.extend(ns.clip_frags);
            count_clean_ref_frags(&ns.reads, c.start, &norm_alt, &mut norm_ref);
        } else if let Some(model) = normal_models.get(&(c.kind, c.start, c.end, c.svlen)) {
            match model {
                NormalModel::LocalHap {
                    win_lo,
                    win_hi,
                    alt_hap,
                    bg_haps,
                    hs,
                    he,
                    rs,
                    re,
                } => {
                    let idx_alt = verify::place_seed_index(alt_hap);
                    let bg_idxs: Vec<_> = bg_haps.iter().map(|h| verify::place_seed_index(h)).collect();
                    let fetch_lo = if c.kind == Kind::Del && -c.svlen >= 400 {
                        (c.start - reach).min(*win_lo - 100)
                    } else {
                        *win_lo - 100
                    };
                    let ns = fetch_norm(&mut reader, fetch_lo, *win_hi + 100)?;
                    let mut ref_l: FxHashSet<u64> = FxHashSet::default();
                    let mut ref_r: FxHashSet<u64> = FxHashSet::default();
                    for r in &ns.reads {
                        let rlen = r.seq.len() as i64;
                        let (ma, da, ca) = verify::ungapped_place(&r.seq, &r.qual, alt_hap, &idx_alt, costs);
                        let mut best_bg_m = u32::MAX;
                        let mut best_bg_c = f64::INFINITY;
                        let mut best_bg_d = i64::MIN;
                        let mut ref0_d = i64::MIN;
                        for (bi, (bh, bidx)) in bg_haps.iter().zip(&bg_idxs).enumerate() {
                            let (mb, db, cb) = verify::ungapped_place(&r.seq, &r.qual, bh, bidx, costs);
                            if bi == 0 {
                                ref0_d = db;
                            }
                            if cb < best_bg_c {
                                best_bg_m = mb;
                                best_bg_c = cb;
                                best_bg_d = db;
                            }
                        }
                        if ma <= 4
                            && ca + 2.0 < best_bg_c
                            && (verify::spans_point(da, rlen, *hs as i64)
                                || verify::spans_point(da, rlen, *he as i64))
                        {
                            norm_alt.insert(r.frag);
                        } else if best_bg_m < MAX_MISMATCHES && best_bg_c + 2.0 < ca {
                            let on_l = verify::spans_point(best_bg_d, rlen, *rs as i64)
                                || verify::spans_point(ref0_d, rlen, *rs as i64);
                            let on_r = verify::spans_point(best_bg_d, rlen, *re as i64)
                                || verify::spans_point(ref0_d, rlen, *re as i64);
                            if on_l || on_r {
                                norm_ref.insert(r.frag);
                                if on_l {
                                    ref_l.insert(r.frag);
                                }
                                if on_r {
                                    ref_r.insert(r.frag);
                                }
                            }
                        }
                    }
                    if c.kind == Kind::Del && -c.svlen >= 400 {
                        for (left_end, right_start, tlen, frag) in ns.disc_pairs {
                            if early::matches_del_pair(left_end, right_start, tlen, c.start, c.end, reach, cfg) {
                                norm_alt.insert(frag);
                            }
                        }
                    }
                    if c.kind == Kind::Del && *re > *rs {
                        norm_ref_override = Some((ref_l.len() + ref_r.len()).div_ceil(2) as u32);
                    }
                }
                NormalModel::Junction {
                    alt_hap,
                    lref,
                    rref,
                    j_from,
                    j_to,
                    brk_l,
                    brk_r,
                    is_del,
                } => {
                    let flank = 250i64;
                    let fetch_l_lo = if *is_del { *brk_l - reach } else { *brk_l - 400 };
                    let ns_l = fetch_norm(&mut reader, fetch_l_lo, *brk_l + 400)?;
                    let ns_r = if (*brk_r - *brk_l).abs() >= 120 {
                        Some(fetch_norm(&mut reader, *brk_r - 400, *brk_r + 400)?)
                    } else {
                        None
                    };
                    let r_reads = ns_r.as_ref().map_or(&[][..], |s| s.reads.as_slice());
                    let jc = verify::score_junction_reads(
                        ns_l.reads.iter().chain(r_reads),
                        alt_hap,
                        lref,
                        rref,
                        *j_from,
                        *j_to,
                        flank,
                        costs,
                    );
                    norm_alt = jc.alt_frags;
                    norm_ref = jc.ref_frags;
                    if *is_del {
                        for (left_end, right_start, tlen, frag) in ns_l.disc_pairs {
                            if early::matches_del_pair(left_end, right_start, tlen, *brk_l, *brk_r, reach, cfg) {
                                norm_alt.insert(frag);
                            }
                        }
                    } else if *brk_r - *brk_l >= 500 {
                        for (p1, mpos, frag) in ns_l.rf_pairs {
                            if early::matches_rf_pair(p1, mpos, *brk_l, *brk_r, reach) {
                                norm_alt.insert(frag);
                            }
                        }
                    }
                    if (*brk_r - *brk_l).abs() > 0 {
                        norm_ref_override =
                            Some((jc.ref_left_frags.len() + jc.ref_right_frags.len()).div_ceil(2) as u32);
                    }
                }
                NormalModel::OhPair { ohp, bg_haps } => {
                    let flank = 250i64;
                    let lo = (ohp.r_brk.min(ohp.l_brk) - flank).max(0);
                    let hi = (ohp.r_brk.max(ohp.l_brk) + flank).min(contig_len);
                    let juncs = OhPairJunctions::build(ohp, chrom, fasta, None);
                    let idx_l = verify::place_seed_index(&juncs.left_junc);
                    let idx_r = verify::place_seed_index(&juncs.right_junc);
                    let idx_lr = verify::place_seed_index(&juncs.left_ref);
                    let idx_rr = verify::place_seed_index(&juncs.right_ref);
                    let bg_idxs: Vec<_> = bg_haps.iter().map(|h| verify::place_seed_index(h)).collect();
                    let ns = fetch_norm(&mut reader, lo - 200, hi + 200)?;
                    for r in &ns.reads {
                        let rlen = r.seq.len() as i64;
                        let mut bg_m = u32::MAX;
                        let mut bg_c = f64::INFINITY;
                        for (bh, bidx) in bg_haps.iter().zip(&bg_idxs) {
                            let (mb, _, cb) = verify::ungapped_place(&r.seq, &r.qual, bh, bidx, costs);
                            if cb < bg_c {
                                bg_m = mb;
                                bg_c = cb;
                            }
                        }
                        let lhit = verify::ungapped_place_junc(
                            &r.seq,
                            &r.qual,
                            &juncs.left_junc,
                            &idx_l,
                            &juncs.left_ref,
                            juncs.lj,
                            0,
                            true,
                            costs,
                        );
                        let rhit = verify::ungapped_place_junc(
                            &r.seq,
                            &r.qual,
                            &juncs.right_junc,
                            &idx_r,
                            &juncs.right_ref,
                            juncs.rj,
                            juncs.r_shift,
                            false,
                            costs,
                        );
                        let lok = r.bwa_clean_nm == 255
                            && lhit.is_some_and(|(el, _, cl, el_ref, cl_ref)| {
                                el + 3 <= el_ref && cl + 4.0 < cl_ref && !(bg_m <= 3 && bg_c <= cl + 2.0)
                            });
                        let rok = r.bwa_clean_nm == 255
                            && rhit.is_some_and(|(er, _, cr, er_ref, cr_ref)| {
                                er + 3 <= er_ref && cr + 4.0 < cr_ref && !(bg_m <= 3 && bg_c <= cr + 2.0)
                            });
                        if lok || rok {
                            norm_alt.insert(r.frag);
                        } else {
                            let (ml, dl, _) = verify::ungapped_place(&r.seq, &r.qual, &juncs.left_ref, &idx_lr, costs);
                            let (mr, dr, _) = verify::ungapped_place(&r.seq, &r.qual, &juncs.right_ref, &idx_rr, costs);
                            if (ml <= 3 && dl != i64::MIN && dl <= juncs.lj - 10 && dl + rlen >= juncs.lj + 10)
                                || (mr <= 3
                                    && dr != i64::MIN
                                    && dr <= juncs.ref_before_len - 10
                                    && dr + rlen >= juncs.ref_before_len + 10)
                            {
                                norm_ref.insert(r.frag);
                            }
                        }
                    }
                    if ns.disc_ins_fwd.len() >= 2 && ns.disc_ins_rev.len() >= 2 {
                        let n_bilat = ns.disc_ins_fwd.len().min(ns.disc_ins_rev.len());
                        for f in ns.disc_ins_fwd.iter().copied().take(n_bilat) {
                            norm_alt.insert(f);
                        }
                    }
                }
            }
        } else if c.kind == Kind::Ins {
            let ns = fetch_norm(&mut reader, c.start - 450, c.start + 450)?;
            norm_alt.extend(ns.clip_frags);
            count_clean_ref_frags(&ns.reads, c.start, &norm_alt, &mut norm_ref);
        } else {
            let ns = fetch_norm(&mut reader, c.start - reach - 500, c.start + 500)?;
            for (left_end, right_start, tlen, frag) in ns.disc_pairs {
                if left_end <= c.start + 300
                    && right_start >= c.end - 300
                    && right_start <= c.end + reach + 500
                    && tlen > (cfg.insert_median + 3.5 * cfg.insert_sigma) as i64
                {
                    norm_alt.insert(frag);
                }
            }
            count_clean_ref_frags(&ns.reads, c.start, &norm_alt, &mut norm_ref);
        }

        let na = norm_alt.len() as u32;
        let nr = norm_ref_override.unwrap_or(norm_ref.len() as u32);
        call::apply_normal_filter(c, nr, na);
    }
    Ok(())
}
