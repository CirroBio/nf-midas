#!/usr/bin/env python3
"""Insert a species_name column after species_id in each of the given tables, in place."""
import csv
import sys

names_tsv, *tables = sys.argv[1:]

with open(names_tsv, newline="") as handle:
    names = {row["species_id"]: row["species_name"] for row in csv.DictReader(handle, delimiter="\t")}

for table in tables:
    with open(table, newline="") as handle:
        header, *rows = csv.reader(handle, delimiter="\t")
    at = header.index("species_id")
    with open(table, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header[: at + 1] + ["species_name"] + header[at + 1 :])
        writer.writerows(row[: at + 1] + [names[row[at]]] + row[at + 1 :] for row in rows)
