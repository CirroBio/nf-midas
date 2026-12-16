#!/usr/bin/env python3
"""Print a clusters_XX_info.tsv with MIDAS's functional annotation columns added as missing."""
import csv
import sys

# The ratios are parsed as numbers. 0 would claim the genes were screened and found negative.
MISSING_ANNOTATION = {
    "phage_ratio": "nan",
    "plasmid_ratio": "nan",
    "amr_ratio": "nan",
    "me_ratio": "nan",
    "COG_category": "",
    "EC": "",
    "KEGG_Pathway": "",
    "Description": "",
    "PFAMs": "",
}

with open(sys.argv[1], newline="") as handle:
    header, *rows = csv.reader(handle, delimiter="\t")

writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
writer.writerow(header + list(MISSING_ANNOTATION))
writer.writerows(row + list(MISSING_ANNOTATION.values()) for row in rows)
