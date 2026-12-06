#!/usr/bin/env bash
# Build one svx commit and produce every result the version history chart reads.
# See "Version history chart" in AGENTS.md.
#
# usage: scripts/history-chart/run-commit.sh SHA [TAG]   (TAG defaults to the 7-char SHA)
#
#   1. germline, 30x NovaSeq BAM, chr18-22  -> .sv-harness/early/{chr}_{TAG}.*      (line charts)
#   2. germline, 30x BWA-MEM2 CRAM, chr18-22 -> $E/workspace/hg002-bwamem2-eval/svx.{chr}.{TAG}.*
#   3. somatic100x T+100xN, T+30xN, 100x germline and the COLO829 T+N panel -> .sv-harness/generalize/{TAG}_*
#
# Location-aware funnels are written twice: *.funnel.json at --window 100 (what the chart
# plots, comparable with v1-v25) and *.funnel10.json / *.10bp.funnel.json at the current
# 10 bp default. Runs are sequential to stay within RAM; expect about 25 minutes.
set -u
SHA=$1
TAG=${2:-$(git rev-parse --short=7 "$SHA")}
REPO=$(cd "$(dirname "$0")/../.." && pwd)
cd "$REPO"
export CXX=clang++-18 CC=clang-18 SKIP_REFINE=1
TRUVARI_BIN=$(dirname "$(find /home/brentp/.cache/uv/archive-v0 -maxdepth 3 -path '*/bin/truvari' -print -quit)")
command -v truvari >/dev/null || export PATH=$TRUVARI_BIN:$PATH
E=/media/brentp/external4tb
H=$REPO/.sv-harness/history
mkdir -p "$H"
T0=$SECONDS
log() { echo "[$(( (SECONDS - T0) / 60 ))m] $*"; }

funnels() { # bench_dir calls out_prefix [10bp_suffix]
  local e=$1 calls=$2 o=$3 s10=${4:-.funnel10}
  uv run --no-project scripts/sv-funnel.py --window 100 --bench "$e/bench" --truth "$e/truth.no-star.vcf.gz" \
    --bed "$e/confident.bed" --calls "$calls" --json "$o.funnel.json" > "$o.funnel.txt" 2>&1 || log "funnel FAILED $o"
  uv run --no-project scripts/sv-funnel.py --bench "$e/bench" --truth "$e/truth.no-star.vcf.gz" \
    --bed "$e/confident.bed" --calls "$calls" --json "$o$s10.json" > "$o$s10.txt" 2>&1 || log "funnel10 FAILED $o"
}

# ---- build in a private worktree and target dir ----
wt=$H/wt-$TAG
[[ -d $wt ]] || git worktree add --detach "$wt" "$SHA" >/dev/null || { echo "worktree failed"; exit 1; }
sed -i 's|members = \[.*\]|members = ["crates/svx"]|' "$wt/Cargo.toml"
( cd "$wt" && CARGO_TARGET_DIR=$wt/target cargo build --release -p svx > "$H/build-$TAG.log" 2>&1 ) \
  || { echo "BUILD FAILED, see $H/build-$TAG.log"; tail -5 "$H/build-$TAG.log"; exit 1; }
BIN=$H/svx-$TAG
cp "$wt/target/release/svx" "$BIN"
log "$TAG built: sha256 $(sha256sum "$BIN" | cut -d' ' -f1)"
git worktree remove --force "$wt"

# ---- 1. NovaSeq BAM (line charts) ----
OUT=.sv-harness/early
REF=$E/workspace/hg002-30x/input/hs38DH.fa
BAM=$E/workspace/hg002-30x/input/HG002.novaseq.pcr-free.30x.dedup.grch38.bam
for chr in chr20 chr19 chr18 chr21 chr22; do
  o=$OUT/${chr}_$TAG
  "$BIN" call --bam "$BAM" --reference "$REF" --region "$chr" --sample HG002 --threads 8 --out "$o.vcf" 2> "$o.log" \
    || { log "svx FAILED bam $chr"; continue; }
  bgzip -f "$o.vcf" && tabix -f -p vcf "$o.vcf.gz"
  rm -rf "$OUT/eval_${chr}_$TAG"
  bash scripts/benchmark-real-svs.sh "$REF" "$OUT/eval_${chr}_v28b/truth.no-star.vcf.gz" "$OUT/eval_${chr}_v28b/confident.bed" \
    "$o.vcf.gz" "$OUT/eval_${chr}_$TAG" 2 > "$o.bench.log" 2>&1 || log "bench FAILED bam $chr"
  funnels "$OUT/eval_${chr}_$TAG" "$o.vcf.gz" "$o"
  log "bam $chr: $(sed -n 2p "$o.funnel.txt" | tr -s ' ')"
done

# ---- 2. BWA-MEM2 CRAM ----
C=$E/hg002-bwamem2-eval
CRAM=$E/genomic-data/hg002-60x-cram/HG002_Illumina_30x_BWA-MEM2.cram
for chr in chr20 chr19 chr18 chr21 chr22; do
  o=$C/svx.$chr.$TAG
  "$BIN" call --bam "$CRAM" --reference "$C/GRCh38_no_alt.fa" --region "$chr" --sample HG002 --threads 8 \
    --out "$o.vcf" 2> "$C/eval_svx_${chr}_$TAG.log" || { log "svx FAILED cram $chr"; continue; }
  bgzip -f "$o.vcf" && tabix -f -p vcf "$o.vcf.gz"
  rm -rf "$C/eval_svx_${chr}_$TAG"
  bash scripts/benchmark-real-svs.sh "$C/GRCh38_no_alt.fa" data/giab/HG002_GRCh38_v5.0q_stvar.vcf.gz "$C/$chr.confident.bed" \
    "$o.vcf.gz" "$C/eval_svx_${chr}_$TAG" 2 > "$o.bench.log" 2>&1 || log "bench FAILED cram $chr"
  funnels "$C/eval_svx_${chr}_$TAG" "$o.vcf.gz" "$o" .10bp.funnel
  log "cram $chr: $(sed -n 2p "$o.funnel.txt" | tr -s ' ')"
done

# ---- 3. somatic100x and COLO829 panel ----
S=.sv-harness/somatic100x
O=.sv-harness/generalize
mkdir -p $O
R38=$E/workspace/human_g1k_v38_decoy_phix.fasta
run100() { # name truth args...
  local n=${TAG}_$1 truth=$2
  shift 2
  "$BIN" call "$@" --region chr20:30000000-35000000 --reference "$R38" --sample S --threads 8 --out "$O/$n.vcf" 2> "$O/$n.log" \
    || { log "svx FAILED $n"; return; }
  bgzip -f "$O/$n.vcf" && tabix -f -p vcf "$O/$n.vcf.gz"
  rm -rf "$O/eval_$n"
  bash scripts/benchmark-real-svs.sh "$R38" "$truth" $S/bench.bed "$O/$n.vcf.gz" "$O/eval_$n" 2 > "$O/$n.bench.log" 2>&1 \
    || log "bench FAILED $n"
  funnels "$O/eval_$n" "$O/$n.vcf.gz" "$O/$n"
  log "$n: $(sed -n 3p "$O/$n.funnel.txt" | tr -s ' ' | cut -c1-80)"
}
run100 tn100 $S/somatic_truth.vcf.gz --bam $S/tumor_100x.bam --normal-bam $S/normal_100x.bam --somatic
run100 tn30 $S/somatic_truth.vcf.gz --bam $S/tumor_100x.bam --normal-bam $S/normal_30x.bam --somatic
run100 germ100 $S/germline_truth.vcf.gz --bam $S/normal_100x.bam
K=$E/colo829
"$BIN" call --bam $K/COLO829T.panel.cram --normal-bam $K/COLO829R.panel.cram --reference $K/ref/human_g1k_v37.fasta \
  --sample COLO829T --threads 8 --out "$O/${TAG}_colo829.vcf" 2> "$O/${TAG}_colo829.log" || log "svx FAILED colo829"
uv run --no-project scripts/eval-colo829.py --truth $K/truth/truthset_somaticSVs_COLO829.vcf --calls "$O/${TAG}_colo829.vcf" \
  --bed $K/colo829_panel.bed --min-len 50 --label "$TAG" > "$O/${TAG}_colo829.eval.txt" 2>&1
log "colo829: $(grep -m1 Overall "$O/${TAG}_colo829.eval.txt")"

# ---- 4. COLO829T tumor-only chr19+20 (long-read truth PR path) ----
for chr in 19 20; do
  "$BIN" call --bam $K/COLO829T_dedup.realigned.bam --reference $K/ref/human_g1k_v37.fasta \
    --region "$chr" --sample COLO829T --somatic --threads 8 \
    --out "$O/${TAG}_colo829_to_${chr}.vcf" 2> "$O/${TAG}_colo829_to_${chr}.log" \
    || log "svx FAILED colo829_to chr$chr"
done
E="$E" uv run --no-project scripts/eval-colo829-tumoronly.py \
  --calls "$O/${TAG}_colo829_to_19.vcf" "$O/${TAG}_colo829_to_20.vcf" \
  --label "$TAG" > "$O/${TAG}_colo829_to.eval.txt" 2>&1
log "colo829_to: $(grep -m1 'DEL+INS' "$O/${TAG}_colo829_to.eval.txt")"
log "done. Now append a line for $TAG to scripts/history-chart/versions.tsv and run make_chart.py"
