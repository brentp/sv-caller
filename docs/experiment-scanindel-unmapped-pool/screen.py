#!/usr/bin/env python3
"""Bounded local-read availability screen for missed chr19 long insertions."""
import collections
import subprocess
import pysam

ROOT = ".sv-harness/realpanel/whole"
BENCH = f"{ROOT}/eval-dir-A2-chr19/bench/fn.vcf.gz"
BAM = f"{ROOT}/chr19.bam"

text = subprocess.check_output(
    ["bcftools", "query", "-f", "%CHROM\\t%POS\\t%INFO/SVTYPE\\t%INFO/SVLEN\\n", BENCH],
    text=True,
)
rows = sorted(
    (int(pos), abs(int(length)))
    for chrom, pos, svtype, length in (line.split("\t") for line in text.splitlines())
    if chrom == "chr19" and svtype == "INS" and abs(int(length)) >= 1000
)
clusters = []
for row in rows:
    if clusters and row[0] - clusters[-1][-1][0] < 1000:
        clusters[-1].append(row)
    else:
        clusters.append([row])
loci = [max(cluster, key=lambda row: row[1]) for cluster in clusters]

bam = pysam.AlignmentFile(BAM, "rb")
rows_out = []
for pos, length in loci:
    total = clips = q20_clips = mate_unmapped = 0
    for read in bam.fetch("chr19", max(0, pos - 300), pos + 300):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        total += 1
        mate_unmapped += bool(read.is_paired and read.mate_is_unmapped)
        cigar = read.cigartuples or []
        if not cigar or (cigar[0][0] != 4 and cigar[-1][0] != 4):
            continue
        clip_len = cigar[0][1] if cigar[0][0] == 4 else cigar[-1][1]
        if clip_len < 30:
            continue
        clips += 1
        qualities = read.query_qualities
        clip_qualities = (
            qualities[:clip_len] if cigar[0][0] == 4 else qualities[-clip_len:]
        ) if qualities else []
        if clip_qualities and sum(q >= 20 for q in clip_qualities) >= 0.8 * len(clip_qualities):
            q20_clips += 1
    rows_out.append((pos, length, total, clips, q20_clips, mate_unmapped))

print(f"non-overlapping windows: {len(rows_out)}; source truth records: {len(rows)}")
print("windows, primary reads, >=30bp clips, Q20>=80% clips, mapped anchors with mate_unmapped:")
print(len(rows_out), *(sum(row[i] for row in rows_out) for i in range(2, 6)))
print("per-window position,length,reads,clips,q20clips,mate_unmapped")
for row in rows_out:
    print(*row, sep="\t")
print("idxstats unmapped row:", subprocess.check_output(["samtools", "idxstats", BAM], text=True).splitlines()[-1])
