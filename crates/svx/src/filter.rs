//! Unified single-stage SV filtering with named thresholds and distinct per-rule VCF filter IDs.
//!
//! Every candidate call (assembled or direct, intrachromosomal or interchromosomal BND) is
//! evaluated here after annotation and genotyping. Single-call rules are order-independent
//! (each rule inspects call evidence directly and appends its own filter ID without clearing
//! prior filters); the pairwise cancelling tandem-repeat guard runs once over surviving PASS
//! calls.

use rustc_hash::FxHashSet;

use crate::call::{self, Call, CallOrigin, CallParams, DepthNoise, Kind};
use crate::early::{EarlyConfig, InsAnchor};
use crate::fasta::Fasta;
use crate::scan::{ContigEvidence, BIN};
use crate::seq;

// --- Distinct VCF FILTER IDs (all registered in `vcf::header`) ---

pub const FLT_LOW_SUPPORT: &str = "LowSupport";
pub const FLT_LOW_BWA_SUPPORT: &str = "LowBwaSupport";
pub const FLT_LOW_MEI_PE: &str = "LowMeiPe";
pub const FLT_SMALL: &str = "Small";
pub const FLT_REF_GENOTYPE: &str = "RefGenotype";
pub const FLT_LOW_QUAL: &str = "LowQual";
pub const FLT_LOW_GQ: &str = "LowGq";
pub const FLT_LOW_AF: &str = "LowAlleleFraction";
pub const FLT_LOW_OH_AF: &str = "LowOhAf";
pub const FLT_UNBRIDGED: &str = "Unbridged";
pub const FLT_FLAT_DEPTH: &str = "FlatDepth";
pub const FLT_BASE_FLAT_DEPTH: &str = "BaseFlatDepth";
pub const FLT_PAIR_DEL_NO_LOSS: &str = "PairDelNoLoss";
pub const FLT_SA_DEL_NO_LOSS: &str = "SaDelNoLoss";
pub const FLT_DUP_FLAT_DEPTH: &str = "DupFlatDepth";
pub const FLT_DUP_PARALOG: &str = "DupParalog";
pub const FLT_INV_PARALOG: &str = "InvParalog";
pub const FLT_PAIR_DEL_PARALOG: &str = "PairDelParalog";
pub const FLT_PAIR_DEL_HIGH_MM: &str = "PairDelHighMm";
pub const FLT_PAIRS_ONLY: &str = "PairsOnly";
pub const FLT_MAX_DEPTH: &str = "MaxDepth";
pub const FLT_LOW_MQ_MAX_DEPTH: &str = "LowMqMaxDepth";
pub const FLT_REPEAT_SHIFT: &str = "RepeatShift";
pub const FLT_HAP_DELTA_CONFLICT: &str = "HapDeltaConflict";
pub const FLT_FLANK_HOMOLOGY: &str = "FlankHomology";
pub const FLT_OVER_BRIDGED_DEL: &str = "OverBridgedDel";
pub const FLT_UNPAIRED_TR_SV: &str = "UnpairedTrSv";
pub const FLT_TR_COMPLEX_SUB: &str = "TrComplexSub";
pub const FLT_DEL_COLLAPSE: &str = "DelCollapse";
pub const FLT_DEL_PHYS_LEN: &str = "DelPhysLen";
pub const FLT_LOW_READ_QUAL: &str = "LowReadQual";
pub const FLT_INS_NO_CONTRACT: &str = "InsNoContract";
pub const FLT_SPAN_UNCONFIRMED: &str = "SpanUnconfirmed";

// --- Named filter thresholds ---

/// Minimum BWA-divergent supporting fragments (`bwa_clean_nm >= 4`) for assembled calls.
const MIN_SV_BWA_READS: u32 = 2;
/// Minimum PE pairs on a `>= 500 bp` assembled DEL to rescue `LowBwaSupport`.
const DEL_PE_RESCUE_MIN_PAIRS: u32 = 4;
/// Minimum bridge coverage for homozygous / depth-loss `LowBwaSupport` DEL rescue.
const DEL_DEPTH_RESCUE_MIN_BRIDGE: u32 = 3;
/// Minimum GQ and QUAL below which assembled / MEI calls fail `LowGq`.
const MIN_GQ: f64 = 18.0;
const MIN_QUAL_FOR_LOW_GQ: f64 = 30.0;
/// Minimum depth-scaled bridge relaxation support floor.
const BRIDGE_RELAX_MIN_SUPPORT: usize = 4;
/// Minimum assembled DEL length (bp) for the over-bridged repeat-shift check (`bridge > 2 * alt`).
const OVER_BRIDGED_DEL_MIN_LEN: i64 = 250;
/// Minimum assembled DEL length (bp) requiring discordant-pair or depth-loss confirmation.
const UNPAIRED_DEL_MIN_LEN: i64 = 500;
/// Minimum TR DUP length (bp) requiring discordant-pair support.
const UNPAIRED_TR_SV_MIN_LEN: i64 = 1_500;
/// Minimum `min(alt.len(), ref_len)` (bp) in a tandem repeat flagged as `TrComplexSub`.
const TR_COMPLEX_SUB_MIN_LEN: usize = 40;
/// Minimum SplitDup length (bp) and AF for binned copy-number verification.
const SPLIT_DUP_DEPTH_MIN_LEN: i64 = 300;
const SPLIT_DUP_DEPTH_MIN_AF: f64 = 0.25;
const SPLIT_DUP_FLANK_GAP: i64 = 200;
const SPLIT_DUP_FLANK_WIDTH: i64 = 600;
/// Total depth multiple (`mq20 + low_mq`) and low-MAPQ fraction limits for `LowMqMaxDepth`.
const LOW_MQ_DEPTH_MIN_MEDIAN: f64 = 4.0;
const LOW_MQ_TOTAL_DEPTH_FACTOR: f64 = 3.5;
const LOW_MQ_FRAC_LIMIT: f64 = 0.60;
const PAIR_DEL_PE_DEPTH_FACTOR: f64 = 3.0;
/// Minimum AF for somatic non-MEI `OhPair` insertions (non-TR and TR).
const SOMATIC_OH_MIN_AF: f64 = 0.10;
const SOMATIC_TR_OH_MIN_AF: f64 = 0.20;
/// VAF-invariant effective copy-depth ceiling `(REFR + 0.5*SUP) / med` for low/moderate-AF
/// (`< 0.50`) non-MEI `OhPair` insertions, catching collapsed 2x paralogs.
const OH_PARALOG_EFF_DEPTH_FACTOR: f64 = 0.90;
const OH_PARALOG_MAX_AF: f64 = 0.50;
/// Minimum length (bp) for large DEL depth-loss `LowGq` exemption and SA-DEL / pair-DEL checks.
const LARGE_DEL_MIN_LEN: i64 = 1_000;
/// Minimum discordant-pair support to override somatic `DelCollapse`.
const DEL_COLLAPSE_MIN_PAIRS: u32 = 4;
/// Minimum per-read Phred likelihood advantage (`3.0 nats ≈ 13.0 Phred`, i.e. 20:1 average Bayes
/// factor per ALT fragment over the best no-SV background) for unpaired assembled deletions at
/// least one read length long.
const MIN_DEL_QUAL_PER_READ: f64 = 13.0;
/// Inward discordant/unmapped mate anchor depth fraction and search radius for MEI calls.
const MEI_PE_DEPTH_FRAC: f64 = 0.06;
const MEI_PE_WINDOW: i64 = 500;
const MEI_PE_SIDE_SLOP: i64 = 80;
/// Breakend direct/inverted 11-mer similarity thresholds for paralogous repeat guards.
const PARALOG_PAIR_DEL_DIR_SIM: f64 = 0.12;
const PARALOG_INV_SIM: f64 = 0.12;
const PARALOG_GERMLINE_DUP_DIR_SIM: f64 = 0.25;
const PARALOG_SOMATIC_DUP_DIR_SIM: f64 = 0.15;
/// Maximum distance (bp) and relative size difference for cancelling opposite-sign TR pairs.
const REPEAT_SHIFT_MAX_DIST: i64 = 450;
const REPEAT_SHIFT_MIN_DIFF: i64 = 60;

/// Contig-level context shared across all filter evaluations on one chromosome.
pub struct ContigFilterCtx<'a> {
    pub chrom: &'a str,
    pub fasta: &'a Fasta,
    pub ev: &'a ContigEvidence,
    pub noise: &'a DepthNoise,
    pub low_mq_depth: &'a [u32],
    pub median_depth: f64,
    /// Interchromosomal / unmapped mate anchors sorted by `pos` (for `Mei` PE check).
    pub iu_anchors: &'a [InsAnchor],
    pub params: &'a CallParams,
    pub cfg: &'a EarlyConfig,
}

fn push_unique(filters: &mut Vec<&'static str>, id: &'static str) {
    if !filters.contains(&id) {
        filters.push(id);
    }
}

fn mean_depth_bins(depth: &[u32], a: i64, b: i64) -> f64 {
    let lo = (a.max(0) / BIN) as usize;
    let hi = ((b.max(a) / BIN) as usize).min(depth.len());
    if hi <= lo {
        return 0.0;
    }
    let s: u64 = depth[lo..hi].iter().map(|&v| u64::from(v)).sum();
    s as f64 / (hi - lo) as f64
}

fn count_mei_pe_anchors(iu_anchors: &[InsAnchor], pos: i64) -> usize {
    let (lo, hi) = (pos - MEI_PE_WINDOW, pos + MEI_PE_WINDOW);
    let i0 = iu_anchors.partition_point(|a| a.pos < lo);
    let mut pe_frags: FxHashSet<u64> = FxHashSet::default();
    for a in &iu_anchors[i0..] {
        if a.pos > hi {
            break;
        }
        if (a.right_facing && a.pos <= pos + MEI_PE_SIDE_SLOP)
            || (!a.right_facing && a.pos >= pos - MEI_PE_SIDE_SLOP)
        {
            pe_frags.insert(a.frag);
        }
    }
    pe_frags.len()
}

/// Apply the unified filter stage to all intrachromosomal calls (assembled or direct).
///
/// Clears any existing filters first so the function is idempotent, evaluates every single-call
/// rule independently with its own filter ID, and finally runs the pairwise cancelling TR check
/// on surviving PASS assembled calls.
pub fn apply_contig_filters(calls: &mut [Call], ctx: &ContigFilterCtx<'_>) {
    let min_support = call::min_support_for(ctx.median_depth, ctx.params);
    let min_bridge = if ctx.params.min_bridge_fraction > 0.0 {
        (ctx.params.min_bridge_fraction * ctx.median_depth).round() as u32
    } else {
        1
    };
    let min_mei_pe = ((MEI_PE_DEPTH_FRAC * ctx.median_depth).round() as usize).max(ctx.cfg.min_support);

    for c in calls.iter_mut() {
        c.filters.clear();
        apply_single_call_filters(c, ctx, min_support, min_bridge, min_mei_pe);
    }

    apply_pairwise_repeat_shift(calls);
}

fn apply_single_call_filters(
    c: &mut Call,
    ctx: &ContigFilterCtx<'_>,
    min_support: usize,
    min_bridge: u32,
    min_mei_pe: usize,
) {
    let p = ctx.params;
    let ev = ctx.ev;
    let noise = ctx.noise;
    let med = ctx.median_depth;
    let af = c.allele_fraction();
    let abs_len = c.svlen.abs();
    let fl = call::ratio_flank(abs_len);
    let frac = call::depth_test_fraction(c.frags.len(), c.ref_reads, p.somatic);
    let loss_shown = c.depth_ratio.is_some_and(|r| noise.loss_shown(abs_len, fl, r));
    let gain_shown = c.depth_ratio.is_some_and(|r| noise.gain_shown(abs_len, fl, r));

    // 1. Core support, size, genotype, quality, and allele fraction rules.
    let del_depth_or_hom_rescue = !p.somatic
        && c.origin.is_assembled()
        && c.kind == Kind::Del
        && c.frags.len() >= ctx.cfg.min_support.max(4)
        && c.bridge.is_some_and(|b| b >= DEL_DEPTH_RESCUE_MIN_BRIDGE)
        && ((c.gt == (1, 1) && c.ref_reads == 0) || loss_shown);
    let del_pe_rescue = c.origin.is_assembled()
        && c.kind == Kind::Del
        && -c.svlen >= 500
        && c.pairs >= DEL_PE_RESCUE_MIN_PAIRS
        && c.frags.len() >= ctx.cfg.min_support;
    let dup_rf_rescue = c.origin.is_assembled()
        && c.kind == Kind::Dup
        && c.svlen >= 500
        && c.pairs > 0
        && c.frags.len() >= ctx.cfg.min_support;
    let need_support = if del_pe_rescue || dup_rf_rescue {
        ctx.cfg.min_support
    } else if del_depth_or_hom_rescue {
        ctx.cfg.min_support.max(4)
    } else {
        min_support
    };
    if c.frags.len() < need_support {
        push_unique(&mut c.filters, FLT_LOW_SUPPORT);
    }

    if matches!(c.origin, CallOrigin::LocalHap | CallOrigin::Junction | CallOrigin::SplitDup)
        && c.sv_bwa_reads < MIN_SV_BWA_READS
        && !del_depth_or_hom_rescue
        && !del_pe_rescue
        && !dup_rf_rescue
    {
        push_unique(&mut c.filters, FLT_LOW_BWA_SUPPORT);
    }

    if c.kind != Kind::Bnd && !c.is_unknown_ins() && abs_len < p.min_len {
        push_unique(&mut c.filters, FLT_SMALL);
    }

    if c.gt == (0, 0) {
        push_unique(&mut c.filters, FLT_REF_GENOTYPE);
    } else if c.qual < p.min_qual {
        push_unique(&mut c.filters, FLT_LOW_QUAL);
    }

    if c.frags.len() + c.ref_reads as usize > 0 && af < p.min_allele_fraction {
        push_unique(&mut c.filters, FLT_LOW_AF);
    }

    // 2. Assembled haplotype / bridge / GQ / repeat rules.
    if c.origin.is_assembled() {
        let needed = if c.joined { 1 } else { min_bridge };
        let relaxed_bridge =
            c.frags.len() >= min_support.max(BRIDGE_RELAX_MIN_SUPPORT) && c.bridge.is_some_and(|b| b >= 1);
        if c.bridge.is_some_and(|b| b < needed) && !relaxed_bridge {
            push_unique(&mut c.filters, FLT_UNBRIDGED);
        }

        let large_del_depth = c.kind == Kind::Del && -c.svlen >= LARGE_DEL_MIN_LEN && loss_shown;
        if c.gq < MIN_GQ && c.qual < MIN_QUAL_FOR_LOW_GQ && !large_del_depth {
            push_unique(&mut c.filters, FLT_LOW_GQ);
        }

        if c.hap_delta_conflict {
            push_unique(&mut c.filters, FLT_HAP_DELTA_CONFLICT);
        }
        if c.flank_hom_one_sided {
            push_unique(&mut c.filters, FLT_FLANK_HOMOLOGY);
        }
        let alt_gap = if c.gap_reads > 0 { c.gap_reads } else { c.frags.len() as u32 };
        if c.kind == Kind::Del
            && -c.svlen >= OVER_BRIDGED_DEL_MIN_LEN
            && c.pairs < DEL_PE_RESCUE_MIN_PAIRS
            && c.bridge.is_some_and(|b| {
                b > 2 * alt_gap || (!loss_shown && 2 * b > 3 * alt_gap)
            })
        {
            push_unique(&mut c.filters, FLT_OVER_BRIDGED_DEL);
        }
        if (matches!(c.kind, Kind::Del | Kind::Dup)
            && c.tr
            && abs_len >= UNPAIRED_TR_SV_MIN_LEN
            && c.pairs == 0)
            || (c.kind == Kind::Del
                && -c.svlen >= UNPAIRED_DEL_MIN_LEN
                && c.pairs == 0
                && !loss_shown)
        {
            push_unique(&mut c.filters, FLT_UNPAIRED_TR_SV);
        }
        if c.tr
            && c.alt
                .as_ref()
                .is_some_and(|a| a.len().min((c.end - c.start).max(0) as usize) >= TR_COMPLEX_SUB_MIN_LEN)
        {
            push_unique(&mut c.filters, FLT_TR_COMPLEX_SUB);
        }
        if c.del_collapse_suspect && c.pairs < DEL_COLLAPSE_MIN_PAIRS && !loss_shown {
            push_unique(&mut c.filters, FLT_DEL_COLLAPSE);
        }
        if c.del_phys_collapsed
            && c.pairs < DEL_COLLAPSE_MIN_PAIRS
            && !(c.ref_reads == 0 && c.depth_ratio.is_some_and(|r| r < 0.25))
        {
            push_unique(&mut c.filters, FLT_DEL_PHYS_LEN);
        }
        if c.origin == CallOrigin::LocalHap
            && c.kind == Kind::Del
            && -c.svlen >= p.read_len.max(50)
            && c.pairs == 0
            && c.raw_qual / f64::from(alt_gap.max(1)) < MIN_DEL_QUAL_PER_READ
        {
            push_unique(&mut c.filters, FLT_LOW_READ_QUAL);
        }
        if c.ins_no_contract {
            push_unique(&mut c.filters, FLT_INS_NO_CONTRACT);
        }
        if c.span_unconfirmed {
            push_unique(&mut c.filters, FLT_SPAN_UNCONFIRMED);
        }
    }

    // 3. Origin-specific quality / anchor / AF checks (`Mei`, `OhPair`, `SplitDup`).
    if c.origin == CallOrigin::Mei && c.gq < MIN_GQ && c.qual < MIN_QUAL_FOR_LOW_GQ {
        push_unique(&mut c.filters, FLT_LOW_GQ);
    }
    if c.family.is_some()
        && med >= LOW_MQ_DEPTH_MIN_MEDIAN
        && count_mei_pe_anchors(ctx.iu_anchors, c.start) < min_mei_pe
    {
        push_unique(&mut c.filters, FLT_LOW_MEI_PE);
    }

    if p.somatic && c.origin == CallOrigin::OhPair && c.family.is_none() {
        let min_oh_af = if c.tr { SOMATIC_TR_OH_MIN_AF } else { SOMATIC_OH_MIN_AF };
        if af < min_oh_af {
            push_unique(&mut c.filters, FLT_LOW_OH_AF);
        }
    }

    // 4. Breakend coverage / mappability (`MaxDepth`, `LowMqMaxDepth`).
    let breakends: &[i64] = if matches!(c.kind, Kind::Del | Kind::Dup | Kind::Inv) {
        &[c.start, c.end]
    } else {
        &[c.start]
    };
    if breakends
        .iter()
        .any(|&b| ev.depth(b - BIN, b + BIN).is_some_and(|d| d > p.max_depth_factor * med))
    {
        push_unique(&mut c.filters, FLT_MAX_DEPTH);
    }

    if med >= LOW_MQ_DEPTH_MIN_MEDIAN {
        let check_ins_low_mq = c.origin == CallOrigin::OhPair
            || (c.origin == CallOrigin::SplitDup && c.kind == Kind::Ins);
        if check_ins_low_mq {
            let mq20_d = seq::mean_depth(&ev.depth, c.start - BIN, c.start + BIN);
            let low_d = seq::mean_depth(ctx.low_mq_depth, c.start - BIN, c.start + BIN);
            let tot_d = mq20_d + low_d;
            let oh_paralog_depth = p.somatic
                && c.origin == CallOrigin::OhPair
                && c.family.is_none()
                && af < OH_PARALOG_MAX_AF
                && (f64::from(c.ref_reads) + 0.5 * c.frags.len() as f64)
                    >= OH_PARALOG_EFF_DEPTH_FACTOR * med;
            if tot_d > LOW_MQ_TOTAL_DEPTH_FACTOR * med
                || (tot_d > 0.0 && low_d / tot_d > LOW_MQ_FRAC_LIMIT)
                || oh_paralog_depth
            {
                push_unique(&mut c.filters, FLT_LOW_MQ_MAX_DEPTH);
            }
        }
        if c.origin == CallOrigin::PairOnly && c.kind == Kind::Del {
            let bad_be = f64::from(c.pairs) > PAIR_DEL_PE_DEPTH_FACTOR * med
                || [c.start, c.end].iter().any(|&bp| {
                    let mq20_d = seq::mean_depth(&ev.depth, bp - BIN, bp + BIN);
                    let low_d = seq::mean_depth(ctx.low_mq_depth, bp - BIN, bp + BIN);
                    let tot_d = mq20_d + low_d;
                    tot_d > LOW_MQ_TOTAL_DEPTH_FACTOR * med
                        || (tot_d > 0.0 && low_d / tot_d > LOW_MQ_FRAC_LIMIT)
                });
            if bad_be {
                push_unique(&mut c.filters, FLT_LOW_MQ_MAX_DEPTH);
            }
        }
    }

    // 5. All deletion and duplication depth tests routed through `DepthNoise`.
    if c.kind == Kind::Del {
        if !p.somatic {
            if c.depth_ratio
                .is_some_and(|r| noise.del_contradicted(abs_len, fl, r, 0.5))
            {
                push_unique(&mut c.filters, FLT_FLAT_DEPTH);
            } else if c.origin == CallOrigin::LocalHap
                && c.depth_ratio.is_none()
                && c.base_depth_ratio
                    .is_some_and(|r| noise.base_del_contradicted(abs_len, r, 0.5))
            {
                push_unique(&mut c.filters, FLT_BASE_FLAT_DEPTH);
            }
        } else if (c.origin.is_assembled()
            || (c.origin == CallOrigin::PairOnly && -c.svlen >= LARGE_DEL_MIN_LEN))
            && !loss_shown
            && c.depth_ratio
                .is_some_and(|r| noise.del_contradicted(abs_len, fl, r, frac))
        {
            push_unique(&mut c.filters, FLT_FLAT_DEPTH);
        }

        if c.origin == CallOrigin::PairOnly {
            if c.pairs > 0 && 3 * c.hi_mm_pairs >= 2 * c.pairs && !loss_shown {
                push_unique(&mut c.filters, FLT_PAIR_DEL_HIGH_MM);
            }
            let long = -c.svlen >= p.depth_min_len;
            if (long && c.depth_ratio.is_none())
                || (!long && c.pairs < (2 * p.min_pair_only) as u32)
            {
                push_unique(&mut c.filters, FLT_PAIRS_ONLY);
            }
            if -c.svlen < LARGE_DEL_MIN_LEN {
                let contradicted = c
                    .depth_ratio
                    .is_some_and(|r| noise.del_contradicted(abs_len, fl, r, frac));
                if !loss_shown || contradicted {
                    push_unique(&mut c.filters, FLT_PAIR_DEL_NO_LOSS);
                }
            } else {
                if call::spans_n_gap(ctx.fasta, ctx.chrom, c.start, c.end)
                    || c.depth_ratio
                        .is_some_and(|r| !noise.loss_shown_sigma(abs_len, fl, r, 2.0))
                {
                    push_unique(&mut c.filters, FLT_PAIR_DEL_NO_LOSS);
                }
                let (dir_sim, _) = call::breakend_kmer_sim(ctx.fasta, ctx.chrom, c.start, c.end);
                if dir_sim >= PARALOG_PAIR_DEL_DIR_SIM && !loss_shown {
                    push_unique(&mut c.filters, FLT_PAIR_DEL_PARALOG);
                }
            }
        }

        if c.origin == CallOrigin::Rearr {
            if -c.svlen < LARGE_DEL_MIN_LEN {
                let contradicted = c
                    .depth_ratio
                    .is_some_and(|r| noise.del_contradicted(abs_len, fl, r, frac));
                if !loss_shown || contradicted {
                    push_unique(&mut c.filters, FLT_SA_DEL_NO_LOSS);
                }
            } else if c.depth_ratio.is_some() && !loss_shown {
                push_unique(&mut c.filters, FLT_SA_DEL_NO_LOSS);
            }
        }
    }

    if p.somatic
        && c.origin == CallOrigin::SplitDup
        && c.kind == Kind::Dup
        && !c.tr
        && c.pairs <= 1
        && c.depth_ratio
            .is_some_and(|dr| noise.loss_shown_sigma(abs_len, fl, dr, 1.5))
    {
        push_unique(&mut c.filters, FLT_DUP_FLAT_DEPTH);
    }

    if c.origin == CallOrigin::SplitDup
        && (!p.somatic || !c.tr)
        && af >= SPLIT_DUP_DEPTH_MIN_AF
        && c.svlen >= SPLIT_DUP_DEPTH_MIN_LEN
    {
        let dup_end = c.start + c.svlen;
        let inside = mean_depth_bins(&ev.depth, c.start, dup_end);
        let flank = 0.5
            * (mean_depth_bins(
                &ev.depth,
                c.start - SPLIT_DUP_FLANK_GAP - SPLIT_DUP_FLANK_WIDTH,
                c.start - SPLIT_DUP_FLANK_GAP,
            ) + mean_depth_bins(
                &ev.depth,
                dup_end + SPLIT_DUP_FLANK_GAP,
                dup_end + SPLIT_DUP_FLANK_GAP + SPLIT_DUP_FLANK_WIDTH,
            ));
        if flank > 0.0 {
            let ratio = inside / flank;
            let confirmed_gain = p.somatic && noise.gain_shown(c.svlen, SPLIT_DUP_FLANK_WIDTH, ratio);
            if !confirmed_gain && noise.dup_contradicted(c.svlen, SPLIT_DUP_FLANK_WIDTH, ratio, frac) {
                push_unique(&mut c.filters, FLT_DUP_FLAT_DEPTH);
            }
        }
    }

    if c.origin == CallOrigin::Rearr && c.kind == Kind::Dup {
        if !p.somatic {
            if c.depth_ratio
                .is_some_and(|dr| noise.dup_contradicted(abs_len, fl, dr, 0.5))
            {
                push_unique(&mut c.filters, FLT_DUP_FLAT_DEPTH);
            }
            if c.sa_reads == 0 {
                let (dir_sim, _) = call::breakend_kmer_sim(ctx.fasta, ctx.chrom, c.start, c.end);
                if dir_sim >= PARALOG_GERMLINE_DUP_DIR_SIM && !gain_shown {
                    push_unique(&mut c.filters, FLT_DUP_PARALOG);
                }
            }
        } else if c.sa_reads < 2 {
            if c.depth_ratio
                .is_some_and(|dr| !noise.gain_shown_sigma(abs_len, fl, dr, 2.0))
            {
                push_unique(&mut c.filters, FLT_DUP_FLAT_DEPTH);
            }
            let (dir_sim, _) = call::breakend_kmer_sim(ctx.fasta, ctx.chrom, c.start, c.end);
            if dir_sim >= PARALOG_GERMLINE_DUP_DIR_SIM
                || (dir_sim >= PARALOG_SOMATIC_DUP_DIR_SIM && !gain_shown)
            {
                push_unique(&mut c.filters, FLT_DUP_PARALOG);
            }
        } else if c.pairs <= 1
            && c.depth_ratio
                .is_some_and(|dr| noise.loss_shown_sigma(abs_len, fl, dr, 1.5))
        {
            push_unique(&mut c.filters, FLT_DUP_FLAT_DEPTH);
        }
    }

    if c.origin == CallOrigin::Rearr && c.kind == Kind::Inv && c.sa_reads == 0 {
        let (dir_sim, rc_sim) = call::breakend_kmer_sim(ctx.fasta, ctx.chrom, c.start, c.end);
        if rc_sim >= PARALOG_INV_SIM || dir_sim >= PARALOG_INV_SIM {
            push_unique(&mut c.filters, FLT_INV_PARALOG);
        }
    }
}

/// Pairwise cancelling opposite-sign tandem-repeat guard on surviving PASS assembled calls.
fn apply_pairwise_repeat_shift(calls: &mut [Call]) {
    calls.sort_by_key(|c| (c.start, c.end));
    let mut mark_shift = vec![false; calls.len()];
    for i in 0..calls.len() {
        if !calls[i].origin.is_assembled() || !calls[i].filters.is_empty() || !calls[i].tr {
            continue;
        }
        for j in (i + 1)..calls.len() {
            if calls[j].start > calls[i].end + REPEAT_SHIFT_MAX_DIST {
                break;
            }
            if !calls[j].origin.is_assembled() || !calls[j].filters.is_empty() || !calls[j].tr {
                continue;
            }
            if calls[i].kind != calls[j].kind {
                let a = calls[i].svlen.abs();
                let b = calls[j].svlen.abs();
                let diff = a.abs_diff(b) as i64;
                if a > 0 && b > 0 && diff <= REPEAT_SHIFT_MIN_DIFF.max((a.max(b) * 2) / 5) {
                    mark_shift[i] = true;
                    mark_shift[j] = true;
                }
            }
        }
    }
    for (i, c) in calls.iter_mut().enumerate() {
        if mark_shift[i] {
            push_unique(&mut c.filters, FLT_REPEAT_SHIFT);
        }
    }
}

/// Apply core support/genotype/quality/AF filters to a candidate interchromosomal BND event.
pub fn bnd_filters(
    n_tot: usize,
    ref_reads: u32,
    gt: (u8, u8),
    qual: f64,
    eff_min: usize,
    p: &CallParams,
) -> Vec<&'static str> {
    let mut filters = Vec::new();
    if n_tot < eff_min {
        filters.push(FLT_LOW_SUPPORT);
    }
    if gt == (0, 0) {
        filters.push(FLT_REF_GENOTYPE);
    } else if qual < p.min_qual {
        filters.push(FLT_LOW_QUAL);
    }
    let alt_f = n_tot as f64;
    if alt_f + f64::from(ref_reads) > 0.0
        && alt_f / (alt_f + f64::from(ref_reads)) < p.min_allele_fraction
    {
        filters.push(FLT_LOW_AF);
    }
    filters
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::path::PathBuf;

    fn test_fasta(seq: &[u8], tag: &str) -> (Fasta, PathBuf) {
        let dir = std::env::temp_dir().join(format!(
            "svx_filter_test_{}_{tag}",
            std::process::id(),
        ));
        let _ = std::fs::create_dir_all(&dir);
        let fa_path = dir.join("ref.fa");
        let fai_path = dir.join("ref.fa.fai");
        let mut f = std::fs::File::create(&fa_path).unwrap();
        writeln!(f, ">chr1").unwrap();
        f.write_all(seq).unwrap();
        writeln!(f).unwrap();
        let mut fai = std::fs::File::create(&fai_path).unwrap();
        writeln!(fai, "chr1\t{}\t6\t{}\t{}", seq.len(), seq.len(), seq.len() + 1).unwrap();
        (Fasta::open(&fa_path).unwrap(), dir)
    }

    fn pseudo_dna(len: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        (0..len)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 62) as usize]
            })
            .collect()
    }

    fn default_cfg(somatic: bool) -> EarlyConfig {
        EarlyConfig {
            bam: PathBuf::new(),
            normal_bam: None,
            reference: PathBuf::new(),
            out: PathBuf::new(),
            region: None,
            sample: "TEST".into(),
            threads: 1,
            insert_median: 420.0,
            insert_sigma: 95.0,
            insert_cdf: Vec::new(),
            read_length: 159,
            min_len: 50,
            min_support: 3,
            min_allele_fraction: if somatic { 0.03 } else { 0.25 },
            min_support_fraction: if somatic { 0.0 } else { 0.15 },
            min_bridge_fraction: if somatic { 0.0 } else { 0.10 },
            hap_prior: 10.0,
            mismap: 1e-6,
            somatic,
            mei_library: None,
            no_mei: true,
            mei_symbolic: false,
            all_tiles: false,
            emit_unknown_ins: true,
        }
    }

    fn mk_call(origin: CallOrigin, kind: Kind, start: i64, end: i64, svlen: i64, n_frags: usize) -> Call {
        let mut c = Call::new(0, start, end, Some(Vec::new()), svlen);
        c.kind = kind;
        c.origin = origin;
        c.assembled = origin.is_assembled();
        c.frags = (1..=n_frags as u64).collect();
        c.sv_bwa_reads = n_frags as u32;
        c.ref_reads = n_frags as u32;
        c.gt = (0, 1);
        c.gq = 60.0;
        c.qual = (n_frags as f64 * 25.0).max(90.0);
        c.raw_qual = c.qual;
        c.bridge = origin.is_assembled().then_some(n_frags as u32);
        c
    }

    #[test]
    fn each_assembled_and_depth_rule_emits_its_own_distinct_filter_id() {
        let seq = pseudo_dna(20_000, 77);
        let (fasta, dir) = test_fasta(&seq, "assembled");
        let mut ev = ContigEvidence { tid: 0, ..Default::default() };
        ev.depth = vec![3_000u32; 200]; // 30x uniform across 20 kb
        let mut low_mq = vec![0u32; 200];
        // Make bin 80 (pos 8000) a high low-MQ pileup (120x low-MQ + 30x MQ20 = 150x > 3.5*30x).
        low_mq[80] = 12_000;
        low_mq[79] = 12_000;
        low_mq[81] = 12_000;

        let noise = DepthNoise::from_grid(
            vec![(200f64.ln(), 0.12), (5_000f64.ln(), 0.06)],
            Some(0.16),
        );
        let cfg = default_cfg(false);
        let params = cfg.to_call_params(420.0, 95.0, 159);
        let ctx = ContigFilterCtx {
            chrom: "chr1",
            fasta: &fasta,
            ev: &ev,
            noise: &noise,
            low_mq_depth: &low_mq,
            median_depth: 30.0,
            iu_anchors: &[],
            params: &params,
            cfg: &cfg,
        };

        // 1. LowBwaSupport (not rescued) vs rescued homozygous LowBwaSupport DEL.
        let mut c_bwa = mk_call(CallOrigin::LocalHap, Kind::Del, 2_000, 2_120, -120, 8);
        c_bwa.sv_bwa_reads = 1;
        let mut c_bwa_hom_rescue = mk_call(CallOrigin::LocalHap, Kind::Del, 2_500, 2_620, -120, 8);
        c_bwa_hom_rescue.sv_bwa_reads = 0;
        c_bwa_hom_rescue.gt = (1, 1);
        c_bwa_hom_rescue.ref_reads = 0;
        c_bwa_hom_rescue.bridge = Some(5);

        // 2. BaseFlatDepth (< 250 bp germline DEL with flat base_depth_ratio).
        let mut c_base_flat = mk_call(CallOrigin::LocalHap, Kind::Del, 3_000, 3_150, -150, 8);
        c_base_flat.base_depth_ratio = Some(0.95);

        // 3. HapDeltaConflict, FlankHomology, OverBridgedDel, UnpairedTrSv, TrComplexSub.
        let mut c_hap_delta = mk_call(CallOrigin::LocalHap, Kind::Del, 4_000, 4_100, -100, 8);
        c_hap_delta.hap_delta_conflict = true;
        let mut c_flank_hom = mk_call(CallOrigin::LocalHap, Kind::Del, 5_000, 5_300, -300, 8);
        c_flank_hom.flank_hom_one_sided = true;
        let mut c_over_br = mk_call(CallOrigin::LocalHap, Kind::Del, 5_500, 5_800, -300, 6);
        c_over_br.bridge = Some(13);
        let mut c_unpaired_tr = mk_call(CallOrigin::LocalHap, Kind::Del, 6_000, 7_600, -1_600, 8);
        c_unpaired_tr.tr = true;
        let mut c_complex = mk_call(CallOrigin::LocalHap, Kind::Del, 7_000, 7_100, -100, 8);
        c_complex.tr = true;
        c_complex.alt = Some(vec![b'A'; 45]);

        // 4. LowMqMaxDepth on OhPair INS at bin 80.
        let mut c_oh_lowmq = mk_call(CallOrigin::OhPair, Kind::Ins, 8_000, 8_000, 0, 8);
        c_oh_lowmq.alt = None;
        c_oh_lowmq.joined = true;

        // 5. SplitDup DupFlatDepth (flat 1.0x depth on >= 300 bp duplication).
        let mut c_split_dup = mk_call(CallOrigin::SplitDup, Kind::Ins, 9_000, 9_000, 500, 8);
        c_split_dup.split_reads = 8;

        // 6. LowMeiPe on direct MEI with zero anchors.
        let mut c_mei = mk_call(CallOrigin::Mei, Kind::Ins, 10_000, 10_000, 300, 8);
        c_mei.family = Some("AluY".into());

        // 7. Pairwise cancelling opposite-sign TR pair -> RepeatShift on both.
        let mut c_rs_del = mk_call(CallOrigin::LocalHap, Kind::Del, 12_000, 12_100, -100, 8);
        c_rs_del.tr = true;
        let mut c_rs_ins = mk_call(CallOrigin::LocalHap, Kind::Ins, 12_150, 12_150, 110, 8);
        c_rs_ins.tr = true;

        // 8. LowGq on low GQ/QUAL assembled call.
        let mut c_low_gq = mk_call(CallOrigin::LocalHap, Kind::Ins, 14_000, 14_000, 80, 8);
        c_low_gq.gq = 10.0;
        c_low_gq.qual = 25.0;

        let mut calls = vec![
            c_bwa,
            c_bwa_hom_rescue,
            c_base_flat,
            c_hap_delta,
            c_flank_hom,
            c_over_br,
            c_unpaired_tr,
            c_complex,
            c_oh_lowmq,
            c_split_dup,
            c_mei,
            c_rs_del,
            c_rs_ins,
            c_low_gq,
        ];
        apply_contig_filters(&mut calls, &ctx);

        let by_pos = |pos: i64| calls.iter().find(|c| c.start == pos).unwrap().filters.clone();
        assert_eq!(by_pos(2_000), vec![FLT_LOW_BWA_SUPPORT]);
        assert!(by_pos(2_500).is_empty(), "hom bridged DEL should rescue LowBwaSupport");
        assert_eq!(by_pos(3_000), vec![FLT_BASE_FLAT_DEPTH]);
        assert_eq!(by_pos(4_000), vec![FLT_HAP_DELTA_CONFLICT]);
        assert_eq!(by_pos(5_000), vec![FLT_FLANK_HOMOLOGY]);
        assert_eq!(by_pos(5_500), vec![FLT_OVER_BRIDGED_DEL]);
        assert_eq!(by_pos(6_000), vec![FLT_UNPAIRED_TR_SV]);
        assert_eq!(by_pos(7_000), vec![FLT_TR_COMPLEX_SUB]);
        assert_eq!(by_pos(8_000), vec![FLT_LOW_MQ_MAX_DEPTH]);
        assert_eq!(by_pos(9_000), vec![FLT_DUP_FLAT_DEPTH]);
        assert_eq!(by_pos(10_000), vec![FLT_LOW_MEI_PE]);
        assert_eq!(by_pos(12_000), vec![FLT_REPEAT_SHIFT]);
        assert_eq!(by_pos(12_150), vec![FLT_REPEAT_SHIFT]);
        assert_eq!(by_pos(14_000), vec![FLT_LOW_GQ]);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn rearr_and_pair_only_filters_use_depth_noise_and_paralog_similarity() {
        let mut seq = pseudo_dna(20_000, 99);
        // Copy 500 bp from 3000..3500 to 6000..6500 (direct paralogous repeat) and revcomp to 11000..11500.
        let block = seq[3_000..3_500].to_vec();
        seq[6_000..6_500].copy_from_slice(&block);
        let rc_block = seq::revcomp(&block);
        seq[11_000..11_500].copy_from_slice(&rc_block);

        let (fasta, dir) = test_fasta(&seq, "rearr");
        let mut ev = ContigEvidence { tid: 0, ..Default::default() };
        ev.depth = vec![3_000u32; 200];
        let low_mq = vec![0u32; 200];
        let noise = DepthNoise::from_grid(
            vec![(200f64.ln(), 0.12), (5_000f64.ln(), 0.05)],
            Some(0.16),
        );
        let cfg = default_cfg(false);
        let params = cfg.to_call_params(420.0, 95.0, 159);
        let ctx = ContigFilterCtx {
            chrom: "chr1",
            fasta: &fasta,
            ev: &ev,
            noise: &noise,
            low_mq_depth: &low_mq,
            median_depth: 30.0,
            iu_anchors: &[],
            params: &params,
            cfg: &cfg,
        };

        // 1. Germline Rearr DUP with flat 1.0x depth and paralogous breakends -> DupFlatDepth + DupParalog.
        let mut c_dup = mk_call(CallOrigin::Rearr, Kind::Dup, 3_250, 6_250, 3_000, 10);
        c_dup.alt = None;
        c_dup.depth_ratio = Some(1.0);
        c_dup.pairs = 10;

        // 2. Germline Rearr DUP with clear 1.5x gain and unique breakends -> PASS.
        let mut c_dup_ok = mk_call(CallOrigin::Rearr, Kind::Dup, 14_000, 16_000, 2_000, 10);
        c_dup_ok.alt = None;
        c_dup_ok.depth_ratio = Some(1.52);
        c_dup_ok.pairs = 10;

        // 3. Pair-only INV between inverted repeats -> InvParalog.
        let mut c_inv = mk_call(CallOrigin::Rearr, Kind::Inv, 3_250, 11_250, 8_000, 10);
        c_inv.alt = None;
        c_inv.pairs = 10;

        // 4. PairOnly DEL with extreme PE pileup (120 > 3 * 30) -> LowMqMaxDepth.
        let mut c_pe_pileup = mk_call(CallOrigin::PairOnly, Kind::Del, 1_000, 1_400, -400, 120);
        c_pe_pileup.alt = None;
        c_pe_pileup.pairs = 120;
        c_pe_pileup.depth_ratio = Some(0.20);

        // 5. Rearr SA-only DEL >= 1 kb with flat depth -> SaDelNoLoss + FlatDepth.
        let mut c_sa_del = mk_call(CallOrigin::Rearr, Kind::Del, 12_000, 13_500, -1_500, 8);
        c_sa_del.alt = None;
        c_sa_del.precise_bp = true;
        c_sa_del.sa_reads = 8;
        c_sa_del.depth_ratio = Some(0.95);

        let mut calls = vec![c_dup, c_dup_ok, c_inv, c_pe_pileup, c_sa_del];
        apply_contig_filters(&mut calls, &ctx);

        let get = |pos: i64, kind: Kind| {
            calls
                .iter()
                .find(|c| c.start == pos && c.kind == kind)
                .unwrap()
                .filters
                .clone()
        };
        assert!(get(3_250, Kind::Dup).contains(&FLT_DUP_FLAT_DEPTH));
        assert!(get(3_250, Kind::Dup).contains(&FLT_DUP_PARALOG));
        assert!(get(14_000, Kind::Dup).is_empty());
        assert_eq!(get(3_250, Kind::Inv), vec![FLT_INV_PARALOG]);
        assert_eq!(get(1_000, Kind::Del), vec![FLT_LOW_MQ_MAX_DEPTH]);
        assert!(get(12_000, Kind::Del).contains(&FLT_SA_DEL_NO_LOSS));

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn somatic_del_collapse_and_low_oh_af_rules_fire_independently() {
        let seq = pseudo_dna(10_000, 123);
        let (fasta, dir) = test_fasta(&seq, "somatic");
        let mut ev = ContigEvidence { tid: 0, ..Default::default() };
        ev.depth = vec![10_000u32; 100]; // 100x somatic depth
        let low_mq = vec![0u32; 100];
        let noise = DepthNoise::from_grid(vec![(200f64.ln(), 0.12), (5_000f64.ln(), 0.05)], Some(0.15));
        let cfg = default_cfg(true);
        let params = cfg.to_call_params(530.0, 115.0, 151);
        let ctx = ContigFilterCtx {
            chrom: "chr1",
            fasta: &fasta,
            ev: &ev,
            noise: &noise,
            low_mq_depth: &low_mq,
            median_depth: 100.0,
            iu_anchors: &[],
            params: &params,
            cfg: &cfg,
        };

        let mut c_col = mk_call(CallOrigin::LocalHap, Kind::Del, 2_000, 2_200, -200, 8);
        c_col.ref_reads = 80;
        c_col.del_collapse_suspect = true;
        c_col.depth_ratio = Some(0.95);

        let mut c_oh = mk_call(CallOrigin::OhPair, Kind::Ins, 4_000, 4_000, 0, 5);
        c_oh.alt = None;
        c_oh.joined = true;
        c_oh.ref_reads = 65; // 7.1% AF < 10% SOMATIC_OH_MIN_AF, below 0.90x paralog depth

        let mut c_oh_tr = mk_call(CallOrigin::OhPair, Kind::Ins, 4_500, 4_500, 0, 10);
        c_oh_tr.alt = None;
        c_oh_tr.joined = true;
        c_oh_tr.tr = true;
        c_oh_tr.ref_reads = 55; // 15.4% AF: >= 10% non-TR but < 20% SOMATIC_TR_OH_MIN_AF

        let mut c_oh_paralog = mk_call(CallOrigin::OhPair, Kind::Ins, 5_000, 5_000, 0, 20);
        c_oh_paralog.alt = None;
        c_oh_paralog.joined = true;
        c_oh_paralog.ref_reads = 85; // 19% AF >= 10%, effective depth 85+10=95 >= 0.90*100

        let mut c_dup_flat = mk_call(CallOrigin::Rearr, Kind::Dup, 6_000, 8_000, 2_000, 10);
        c_dup_flat.alt = None;
        c_dup_flat.pairs = 10;
        c_dup_flat.depth_ratio = Some(1.05); // below 2-sigma gain

        let mut c_phys = mk_call(CallOrigin::LocalHap, Kind::Del, 6_500, 6_900, -400, 8);
        c_phys.ref_reads = 40;
        c_phys.del_phys_collapsed = true;
        c_phys.depth_ratio = Some(0.65); // hairpin coverage dip must NOT bypass DelPhysLen

        let mut c_nocontr = mk_call(CallOrigin::OhPair, Kind::Ins, 7_000, 7_000, 0, 12);
        c_nocontr.alt = None;
        c_nocontr.joined = true;
        c_nocontr.ref_reads = 20;
        c_nocontr.ins_no_contract = true;

        let mut c_mei_oh = mk_call(CallOrigin::OhPair, Kind::Ins, 7_500, 7_500, 300, 10);
        c_mei_oh.joined = true;
        c_mei_oh.family = Some("AluY".into());
        c_mei_oh.ref_reads = 30;

        let mut c_pair_mm = mk_call(CallOrigin::PairOnly, Kind::Del, 8_000, 8_400, -400, 10);
        c_pair_mm.alt = None;
        c_pair_mm.pairs = 10;
        c_pair_mm.hi_mm_pairs = 7;
        c_pair_mm.depth_ratio = Some(0.92); // no copy-loss rescue -> PairDelHighMm fires

        let mut c_pair_mm_rescued = mk_call(CallOrigin::PairOnly, Kind::Del, 8_200, 8_600, -400, 10);
        c_pair_mm_rescued.alt = None;
        c_pair_mm_rescued.pairs = 10;
        c_pair_mm_rescued.hi_mm_pairs = 7;
        c_pair_mm_rescued.depth_ratio = Some(0.45); // strong loss_shown rescues PairDelHighMm

        let mut c_sdup_drop = mk_call(CallOrigin::SplitDup, Kind::Dup, 8_500, 9_700, 1_200, 8);
        c_sdup_drop.alt = None;
        c_sdup_drop.pairs = 0;
        c_sdup_drop.depth_ratio = Some(0.75); // >1.5 sigma below 1.0 in DepthNoise

        let mut c_sdup_tr = mk_call(CallOrigin::SplitDup, Kind::Dup, 8_700, 9_900, 1_200, 8);
        c_sdup_tr.alt = None;
        c_sdup_tr.tr = true; // somatic SplitDup inside TR is exempted
        c_sdup_tr.pairs = 0;
        c_sdup_tr.depth_ratio = Some(0.75);

        let mut c_low_qpr = mk_call(CallOrigin::LocalHap, Kind::Del, 9_000, 9_300, -300, 100);
        c_low_qpr.ref_reads = 40;
        c_low_qpr.qual = 999.0; // VCF display clamped, but raw_qual/100 = 11.5 < 13.0 -> still fires
        c_low_qpr.raw_qual = 1_150.0;

        let mut c_span_unconf = mk_call(CallOrigin::OhPair, Kind::Ins, 9_500, 9_500, 0, 12);
        c_span_unconf.alt = None;
        c_span_unconf.joined = true;
        c_span_unconf.ref_reads = 20;
        c_span_unconf.span_unconfirmed = true;

        let mut calls = vec![
            c_col, c_oh, c_oh_tr, c_oh_paralog, c_dup_flat, c_phys, c_nocontr, c_mei_oh,
            c_pair_mm, c_pair_mm_rescued, c_sdup_drop, c_sdup_tr, c_low_qpr, c_span_unconf,
        ];
        apply_contig_filters(&mut calls, &ctx);

        let get = |pos: i64| calls.iter().find(|c| c.start == pos).unwrap().filters.clone();
        assert_eq!(get(2_000), vec![FLT_DEL_COLLAPSE]);
        assert_eq!(get(4_000), vec![FLT_LOW_OH_AF]);
        assert_eq!(get(4_500), vec![FLT_LOW_OH_AF]);
        assert_eq!(get(5_000), vec![FLT_LOW_MQ_MAX_DEPTH]);
        assert_eq!(get(6_000), vec![FLT_DUP_FLAT_DEPTH]);
        assert_eq!(get(6_500), vec![FLT_DEL_PHYS_LEN]);
        assert_eq!(get(7_000), vec![FLT_INS_NO_CONTRACT]);
        assert_eq!(get(7_500), vec![FLT_LOW_MEI_PE]);
        assert!(get(8_000).contains(&FLT_PAIR_DEL_HIGH_MM));
        assert!(get(8_200).is_empty());
        assert_eq!(get(8_500), vec![FLT_DUP_FLAT_DEPTH]);
        assert!(get(8_700).is_empty());
        assert_eq!(get(9_000), vec![FLT_LOW_READ_QUAL]);
        assert_eq!(get(9_500), vec![FLT_SPAN_UNCONFIRMED]);

        let _ = std::fs::remove_dir_all(&dir);
    }
}
