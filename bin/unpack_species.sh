#!/bin/bash
# Unpack per-species archives into the folder layout that MIDAS reads.
set -euo pipefail
kind=$1; archives=$2; db=$3

case $kind in
    pangenome)
        mkdir -p "$db/pangenomes"
        for archive in "$archives"/*.tar.gz; do
            tar -xzf "$archive" -C "$db/pangenomes"
        done ;;
    repgenome)
        for archive in "$archives"/*.tar.gz; do
            genome=$(basename "$archive" .tar.gz)
            species=$(awk -F'\t' -v genome="$genome" '$1 == genome {print $2; exit}' "$db/genomes.tsv")
            mkdir -p "$db/gene_annotations/$species"
            tar -xzf "$archive" -C "$db/gene_annotations/$species"
        done ;;
    *) echo "Unknown archive kind: $kind" >&2; exit 1 ;;
esac
