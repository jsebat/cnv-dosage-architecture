#!/usr/bin/env bash
# vat_prefilter_plof.sh -- pre-filter the All of Us Variant Annotation Table (VAT) to rare canonical-transcript pLoF rows, as the --vat
# input of plof_carriers_aou.py. The v9 VAT is a single ~188-GB bgzip file with a tabix index; Hail's import_table would scan all of it.
# Here tabix streams each chromosome in parallel and awk keeps rows that
#   - are on the gene's canonical transcript (is_canonical_transcript == "true") and have a gene symbol,
#   - carry one of CONSEQUENCES (the VAT joins several consequences with ',' or '&'; the first listed class that matches is written),
#   - have a cohort alternate-allele frequency gvs_all_af below MAX_AF (rows with an empty gvs_all_af are dropped).
# A variant whose canonical transcripts hit two genes keeps one row per gene. Output: plain TSV with header
#   vid  gene_symbol  gene_id  consequence  is_canonical_transcript  gvs_all_af
# Variant annotations only (no genotypes). On a 64-CPU Workbench VM with the CDR mounted, the v9 VAT took well under an hour.
#
# null model: n/a (annotation filter; no test)
#
# usage: vat_prefilter_plof.sh VAT OUT.tsv [JOBS=24] [MAX_AF=0.01] [CONSEQUENCES=stop_gained,frameshift_variant,splice_acceptor_variant,splice_donor_variant]
set -euo pipefail
VAT=$1; OUT=$2; JOBS=${3:-24}; MAX_AF=${4:-0.01}
CONS=${5:-stop_gained,frameshift_variant,splice_acceptor_variant,splice_donor_variant}
command -v tabix >/dev/null || { echo "tabix not found" >&2; exit 1; }
[ -f "$VAT.tbi" ] || { echo "no tabix index $VAT.tbi" >&2; exit 1; }

hdr=$( (gzip -dc "$VAT" 2>/dev/null || true) | head -n1 )            # header line only (head closes the stream)
col() { printf '%s\n' "$hdr" | tr '\t' '\n' | grep -nx "$1" | cut -d: -f1 || true; }
VID=$(col vid); SYM=$(col gene_symbol); GID=$(col gene_id); CSQ=$(col consequence); CAN=$(col is_canonical_transcript); AF=$(col gvs_all_af)
for v in VID SYM GID CSQ CAN AF; do [ -n "${!v}" ] || { echo "VAT header lacks the column for $v" >&2; exit 1; }; done

TMP=$(mktemp -d "${OUT}.parts.XXXXXX")
cat > "$TMP/filter.awk" <<EOF
BEGIN { n = split(cons, cl, ","); for (i = 1; i <= n; i++) C[cl[i]] = 1 }
\$$CAN == "true" && \$$SYM != "" && \$$AF != "" && \$$AF + 0 < maxaf {
  m = split(\$$CSQ, q, /[,&]/)
  for (i = 1; i <= m; i++) if (q[i] in C) { print \$$VID, \$$SYM, \$$GID, q[i], "true", \$$AF; next }
}
EOF
export VAT TMP CONS MAX_AF
tabix -l "$VAT" > "$TMP/chroms.txt"
xargs -P "$JOBS" -I{} sh -c 'tabix "$VAT" "$1" | awk -F"\t" -v OFS="\t" -v cons="$CONS" -v maxaf="$MAX_AF" -f "$TMP/filter.awk" > "$TMP/$1.tsv" && touch "$TMP/$1.done"' _ {} < "$TMP/chroms.txt"
while read -r c; do [ -f "$TMP/$c.done" ] || { echo "chromosome $c did not finish" >&2; exit 1; }; done < "$TMP/chroms.txt"

printf 'vid\tgene_symbol\tgene_id\tconsequence\tis_canonical_transcript\tgvs_all_af\n' > "$OUT.tmp"
while read -r c; do cat "$TMP/$c.tsv" >> "$OUT.tmp"; done < "$TMP/chroms.txt"
mv "$OUT.tmp" "$OUT"; rm -rf "$TMP"
echo "VAT_FILTER_DONE rows $(($(wc -l < "$OUT") - 1)) | distinct variants $(cut -f1 "$OUT" | tail -n +2 | sort -u | wc -l) | output $OUT"
