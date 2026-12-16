# nf-midas

Strain-level profiling of metagenomes with [MIDAS v3](https://github.com/pollardlab/MIDAS):
species abundance, gene copy number and single nucleotide variants, per sample and merged.

There are two workflows. `main.nf` profiles samples against a database, and
`build_database.nf` builds a database from your own genomes.

Build the container image first, or set `--container` to a copy in a registry:

```bash
docker build --platform linux/amd64 -t midas:3.0.1-local docker
```

## Profile samples

```bash
nextflow run main.nf -profile docker --input samples.csv --db /path/to/database --outdir results
```

`samples.csv` has columns `sample`, `fastq_1` and `fastq_2`. Leave `fastq_2` empty for
single-end reads. Rows with the same sample name are combined. Files must be gzip-compressed,
with adapters and host reads already removed.

`--db` is a folder in the layout of the published databases (a copy of
`https://midasdb.pollard.gladstone.org/v3/gtdb/`) or the output of `build_database.nf`.

Genes and SNVs are profiled for species with a median marker coverage of at least
`--min_marker_coverage` (2) and at least `--min_unique_fraction` (0.5) of their markers
uniquely covered. Skip either step with `--run_genes false` or `--run_snps false`. All
parameters and defaults are in `nextflow.config`.

| Output | Contents |
|---|---|
| `merged/species/` | Abundance, coverage and prevalence of each species |
| `merged/genes/` | Gene copy number, presence, depth and read counts, one folder per species |
| `merged/snps/` | SNV sites, allele frequencies and depths, one folder per species |
| `samples/<sample>/` | MIDAS's output for each sample |
| `species_names.tsv` | Name and representative genome of every species in the database |

If no species passes the merging thresholds, the folder holds `NO_SPECIES_MERGED.txt` instead.

MIDAS reports an SNV only if each of its alleles is found in at least two samples. With two or
three samples, a difference between strains can be missing from `merged/snps/`, and the tables
can be empty. The allele counts for every site are in `samples/<sample>/snps/`.

## Build a database

```bash
nextflow run build_database.nf -profile docker --genomes genomes.csv --outdir my_database
```

`genomes.csv` has one row per genome:

| Column | Contents |
|---|---|
| `genome` | Unique name, from letters, digits, `_`, `.` and `-` |
| `species` | Species name. Genomes with the same name form one pangenome |
| `fasta` | Path to the assembly, optionally gzip-compressed |
| `representative` | Optional. `true` for the genome SNVs are called against; otherwise the first listed |

Contigs shorter than 1,000 bp are dropped. Genomes are not grouped into species for you; use a
tool such as GTDB-Tk or dRep first if you do not know their species.

The database holds only the species you list. Reads from other species are unassigned or go to
a relative, and relative abundances are among the listed species.
