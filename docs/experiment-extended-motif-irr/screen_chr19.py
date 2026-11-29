#!/usr/bin/env python3
"""Exploratory reference-compatible long-motif IRR screen on cached chr19 calls."""
import pysam
from collections import defaultdict
from collections import Counter
import sys

ROOT = "."
BAM_PATH_TEMPLATE = f"{ROOT}/.sv-harness/realpanel/whole/{{chrom}}.bam"
REF_PATH = f"{ROOT}/.sv-harness/realpanel/chr19-chr20-reference.fa"
BENCH_TEMPLATE = f"{ROOT}/.sv-harness/realpanel/whole/eval-mergedseed-v1-{{chrom}}/bench"
MAX_K = 100
MIN_SCORE = 0.80
ANCHOR_MQ = 50
FLANK = 500


def canon(motif):
    rc = motif.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    return min(s[i:] + s[:i] for s in (motif, rc) for i in range(len(s)))


def ref_motif(fasta, chrom, pos0):
    """Return a locally supported reference period/motif at pos0, if any."""
    lo, hi = max(0, pos0 - 100), pos0 + 101
    seq = fasta.fetch(chrom, lo, hi).upper()
    center = pos0 - lo
    best = None
    for k in range(2, min(MAX_K, len(seq) // 2) + 1):
        # Require a 2-copy-plus window centered on the breakpoint.
        left = max(0, center - k)
        right = min(len(seq), center + k)
        # Grow the window to at least two units, centered where possible.
        if right - left < 2 * k:
            left = max(0, min(center - k, len(seq) - 2 * k))
            right = left + 2 * k
        if right - left < 2 * k:
            continue
        pairs = [(i, i + k) for i in range(left, right - k)]
        score = sum(seq[a] == seq[b] for a, b in pairs) / len(pairs)
        if score >= MIN_SCORE:
            motif = canon(seq[left:left + k])
            # EHdn searches the smallest period passing its periodicity test;
            # do likewise so a 74 bp multiple does not mask a 37 bp unit.
            key = (-k, round(score, 6))
            if best is None or key > best[0]:
                best = (key, k, motif, score)
    return None if best is None else best[1:]


def read_motif(seq, k):
    if not seq or len(seq) <= k:
        return 0.0, None
    seq = seq.upper()
    score = sum(seq[i] == seq[i + k] for i in range(len(seq) - k)) / (len(seq) - k)
    if score < MIN_SCORE:
        return score, None
    unit = "".join(Counter(seq[i::k]).most_common(1)[0][0] for i in range(k))
    return score, canon(unit)


def collect_group(vcf_path, label, bam, fasta):
    rows = []
    for rec in pysam.VariantFile(vcf_path):
        chrom = rec.contig
        pos0 = rec.start
        end0 = int(rec.stop)
        svtype = rec.info.get("SVTYPE", "")
        points = [pos0]
        if svtype == "DEL":
            points.append(max(pos0, end0 - 1))
        motifs = [ref_motif(fasta, chrom, p) for p in points]
        candidates = {(m[0], m[1]) for m in motifs if m is not None}
        if not candidates:
            rows.append((label, rec.id, chrom, rec.pos, svtype, 0, 0, 0, 0))
            continue
        # A breakpoint must be in a local reference repeat; identical motif
        # support at both deletion boundaries is reported separately.
        best_k, best_motif = max(candidates, key=lambda x: x[0])
        query_lo = max(0, min(points) - FLANK)
        query_hi = max(points) + FLANK + 151
        frags = defaultdict(list)
        for r in bam.fetch(chrom, query_lo, query_hi):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
                continue
            frags[r.query_name].append(r)
        irr_frag = anchored = irr_reads = 0
        for reads in frags.values():
            flags = []
            for r in reads:
                score, motif = read_motif(r.query_sequence, best_k)
                compatible = motif == best_motif and score >= MIN_SCORE
                flags.append(compatible)
                irr_reads += int(compatible)
            if any(flags):
                irr_frag += 1
                # An anchor is an observed non-IRR mate with MAPQ >=50.
                if any(not flag and reads[i].mapping_quality >= ANCHOR_MQ
                       for i, flag in enumerate(flags)):
                    anchored += 1
        both = len(motifs) == 2 and all(m is not None for m in motifs) and motifs[0][:2] == motifs[1][:2]
        rows.append((label, rec.id, chrom, rec.pos, svtype, best_k, int(both), irr_reads, anchored))
    return rows


def main():
    chrom_arg = sys.argv[1] if len(sys.argv) > 1 else "chr19"
    bam = pysam.AlignmentFile(BAM_PATH_TEMPLATE.format(chrom=chrom_arg), "rb")
    fasta = pysam.FastaFile(REF_PATH)
    bench = BENCH_TEMPLATE.format(chrom=chrom_arg)
    results = []
    for label in ("fp", "tp-comp"):
        results.extend(collect_group(f"{bench}/{label}.vcf.gz", label, bam, fasta))
    print("group\tN\tlocal_repeat\t2-boundary_same_repeat\tany_compatible_IRR\tanchored_IRR")
    for group in ("fp", "tp-comp"):
        rr = [r for r in results if r[0] == group]
        print(group, len(rr), sum(r[5] > 0 for r in rr), sum(r[6] for r in rr),
              sum(r[7] > 0 for r in rr), sum(r[8] > 0 for r in rr), sep="\t")
    print("group\tID\tchrom\tpos\ttype\tperiod\tboth_boundaries\tIRR_reads\tanchored_fragments")
    for r in results:
        print(*r, sep="\t")


if __name__ == "__main__":
    main()
