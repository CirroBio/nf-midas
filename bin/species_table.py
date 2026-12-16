#!/usr/bin/env python3
"""Print species_id, representative and species_name for every species in a MIDASDB."""
import csv
import sys

# GTDB's metadata.tsv and the one written by build_database.nf, respectively.
NAME_COLUMNS = ("GTDB species", "species_name")

genomes_tsv, metadata_tsv = sys.argv[1:]

with open(metadata_tsv, newline="") as handle:
    metadata = csv.DictReader(handle, delimiter="\t")
    name_column = next((c for c in NAME_COLUMNS if c in metadata.fieldnames), None)
    if name_column is None:
        sys.exit(f"metadata.tsv has none of the species name columns {NAME_COLUMNS}: {metadata.fieldnames}")
    names = {row["species_id"]: row[name_column].removeprefix("s__") for row in metadata}

with open(genomes_tsv, newline="") as handle:
    representatives = {
        row["species"]: row["genome"]
        for row in csv.DictReader(handle, delimiter="\t")
        if row["genome_is_representative"] == "1"
    }

print("species_id", "representative", "species_name", sep="\t")
for species_id, genome in sorted(representatives.items()):
    print(species_id, genome, names[species_id], sep="\t")
