#!/bin/bash
# Run merge_genes or merge_snps, name the species, and recompress the tables from lz4 to gzip.
# MIDAS exits with an error when no species passes the merge thresholds, which is a possible
# outcome for a small study rather than a failure, so it is reported in the output instead.
set -euo pipefail
kind=$1; shift

if ! midas "merge_$kind" "$@" . > merge.log 2>&1; then
    cat merge.log
    grep -q 'No (specified) species pass' merge.log || exit 1
    rm -rf "$kind"; mkdir "$kind"
    echo "No species met the depth, coverage and sample count thresholds for merging." > "$kind/NO_SPECIES_MERGED.txt"
    exit 0
fi
cat merge.log

add_species_names.py species_names.tsv "$kind/${kind}_summary.tsv"
find "$kind" -name '*.lz4' | while read -r table; do
    lz4 -dc "$table" | gzip > "${table%.lz4}.gz"
    rm "$table"
done
