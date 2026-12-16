#!/bin/bash
# Arrange staged/1, staged/2, ... as samples/<name>/, in the order the names are given, and
# print the sample list that the MIDAS merge commands take.
set -euo pipefail
printf 'sample_name\tmidas_outdir\n'
index=0
for sample in "$@"; do
    index=$((index + 1))
    mkdir -p "samples/$sample"
    ln -s "$PWD/staged/$index"/* "samples/$sample/"
    printf '%s\tsamples\n' "$sample"
done
