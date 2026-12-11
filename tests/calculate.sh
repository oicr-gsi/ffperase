#!/bin/bash
# Summarise a provisioned output directory into a form a baseline can be compared against:
# the file inventory, the header and row count of each table, and the number of variants
# called artifact and real per mutation type. No image contents or floating-point values.
set -o nounset
set -o errexit
set -o pipefail
export LC_ALL=C

cd "$1" || exit 1

find . -type f | sed 's|^\./||' | sort

for table in *.tsv; do
    [ -e "${table}" ] || continue
    echo "## ${table} $(($(wc -l < "${table}") - 1)) rows"
    head -n 1 "${table}" | tr '\t' '\n' | paste -sd ',' -
done

for table in *_classified.tsv; do
    [ -e "${table}" ] || continue
    echo "## ${table} ARTIFACT_predicts"
    awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "ARTIFACT_predicts") col = i; next }
                { print $col }' "${table}" | sort | uniq -c
done

for vcf in *.vcf.gz; do
    [ -e "${vcf}" ] || continue
    echo "## ${vcf} $(zcat "${vcf}" | grep -vc '^#') records, $(zcat "${vcf}" | grep -v '^#' | awk -F'\t' '$7 ~ /FFPE_ARTIFACT/' | wc -l) FFPE_ARTIFACT"
done
