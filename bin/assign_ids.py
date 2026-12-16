#!/usr/bin/env python3
"""Validate the genome table and write MIDAS's genomes.tsv and metadata.tsv."""
import csv
import re
import sys
from collections import Counter, defaultdict

FIRST_SPECIES_ID = 100001
GENOME_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
TRUE_VALUES = {"true", "1", "yes"}

with open(sys.argv[1], newline="") as handle:
    rows = list(csv.DictReader(handle))

problems = []
for row in rows:
    if not GENOME_NAME.fullmatch(row["genome"]):
        problems.append(f"Genome names may hold only letters, digits, '_', '.' and '-': {row['genome']!r}")
    if not row["species"].strip():
        problems.append(f"Genome {row['genome']} has no species")
problems += [f"Genome {name} is listed {n} times" for name, n in Counter(r["genome"] for r in rows).items() if n > 1]

by_species = defaultdict(list)
for row in rows:
    by_species[row["species"].strip()].append(row)

representatives = {}
for species, members in by_species.items():
    marked = [r["genome"] for r in members if (r.get("representative") or "").strip().lower() in TRUE_VALUES]
    if len(marked) > 1:
        problems.append(f"Species {species} has more than one representative: {', '.join(marked)}")
    representatives[species] = marked[0] if marked else members[0]["genome"]

if not rows:
    problems.append("The genome table is empty")
if problems:
    sys.exit("\n".join(problems))

species_ids = {species: FIRST_SPECIES_ID + i for i, species in enumerate(sorted(by_species))}

with open("genomes.tsv", "w", newline="") as genomes, open("metadata.tsv", "w", newline="") as metadata:
    genomes_out = csv.writer(genomes, delimiter="\t", lineterminator="\n")
    metadata_out = csv.writer(metadata, delimiter="\t", lineterminator="\n")
    genomes_out.writerow(["genome", "species", "representative", "genome_is_representative"])
    metadata_out.writerow(["species_id", "species_name", "representative", "genome_count"])
    for species, members in sorted(by_species.items()):
        representative = representatives[species]
        metadata_out.writerow([species_ids[species], species, representative, len(members)])
        for row in members:
            genomes_out.writerow([row["genome"], species_ids[species], representative, int(row["genome"] == representative)])
