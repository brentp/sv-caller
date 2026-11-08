#!/usr/bin/env bash
# Rebuild resources/mei/human_mei.fa from Dfam consensus sequences (CC0) for mobile elements
# active in humans: AluY subfamilies, L1 pieces (5' end, ORF2, 3' end), SVA_A-F and HERVK.
# Headers put the family name first, since svx labels calls by the first word.
# Joining the L1 pieces into one entry, or keeping one entry per family, found the same
# chr19 insertions with more false positives (docs/svx-experiments.md), so entries stay
# as Dfam defines them.
set -euo pipefail
out=${1:-resources/mei/human_mei.fa}
: > "$out.tmp"
for acc in DF000000002 DF000000053 DF000000055 DF000000056 DF000000057 DF000000066 \
    DF000000226 DF000000316 DF000000225 \
    DF000001067 DF000001068 DF000001069 DF000001070 DF000001071 DF000001072 DF000000188; do
    curl -sf -m 60 "https://dfam.org/api/families/$acc/sequence?format=fasta" |
        awk '/^>/ { print ">" $2 " " substr($1, 2); next } { print }' >> "$out.tmp"
done
mv "$out.tmp" "$out"
grep -c '>' "$out"
