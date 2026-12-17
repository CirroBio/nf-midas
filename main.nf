// Profile metagenomes with MIDAS v3: species abundance, then gene copy number and SNVs for
// the species each sample covers well enough, then merged tables across samples.
//
// --db is a folder in the layout of the published MIDASDBs, where each species is its own
// archive. Only the archives of species detected in a sample are staged: GTDB has 47,893.

process SPECIES_TABLE {
    publishDir "${params.outdir}", mode: 'copy', pattern: 'species_names.tsv'

    input:
    path 'genomes.tar.gz'
    path 'metadata.tar.gz'

    output:
    path 'genomes.tsv', emit: genomes
    path 'species_names.tsv', emit: species

    script:
    """
    tar -xzf genomes.tar.gz
    tar -xzf metadata.tar.gz
    species_table.py genomes.tsv metadata.tsv > species_names.tsv
    """
}

process CONCATENATE_LANES {
    tag "${sample}"

    input:
    tuple val(sample), path(fastq_1, stageAs: 'r1_?/*'), path(fastq_2, stageAs: 'r2_?/*')

    output:
    tuple val(sample), path("${sample}_R1.fastq.gz"), path("${sample}_R2.fastq.gz", optional: true)

    script:
    """
    cat r1_*/* > ${sample}_R1.fastq.gz
    ${fastq_2 ? "cat r2_*/* > ${sample}_R2.fastq.gz" : ''}
    """
}

// Each RUN_ process outputs only its own subfolder: publishing the sample folder itself would
// replace what the other two had put there.
process RUN_SPECIES {
    tag "${sample}"
    label 'align'
    publishDir "${params.outdir}/samples", mode: 'copy'

    input:
    tuple val(sample), path(fastq_1), path(fastq_2)
    path 'db/genomes.tsv'
    path 'markers.tar.gz'
    path 'markers_models.tar.gz'

    output:
    tuple val(sample), path("${sample}/species/species_profile.tsv"), emit: profile
    tuple val(sample), path("${sample}/species"), emit: results

    script:
    """
    mkdir db/markers db/markers_models
    tar -xzf markers.tar.gz -C db/markers
    tar -xzf markers_models.tar.gz -C db/markers_models

    midas run_species \\
        --sample_name ${sample} \\
        -1 ${fastq_1} ${fastq_2 ? "-2 ${fastq_2}" : ''} \\
        --midasdb_name localdb --midasdb_dir db \\
        --word_size ${params.species_word_size} \\
        --aln_cov ${params.aln_cov} \\
        --num_cores ${task.cpus} \\
        .
    """
}

process RUN_GENES {
    tag "${sample}"
    label 'align'
    publishDir "${params.outdir}/samples", mode: 'copy'

    input:
    tuple val(sample), path(fastq_1), path(fastq_2), val(species), path('archives/*')
    path 'db/genomes.tsv'

    output:
    tuple val(sample), path("${sample}/genes")

    script:
    """
    unpack_species.sh pangenome archives db

    midas run_genes \\
        --sample_name ${sample} \\
        -1 ${fastq_1} ${fastq_2 ? "-2 ${fastq_2}" : ''} \\
        --midasdb_name localdb --midasdb_dir db \\
        --species_list ${species.join(',')} --select_threshold=-1 \\
        --aln_speed ${params.aln_speed} \\
        --aln_mode ${params.aln_mode} \\
        --aln_mapid ${params.aln_mapid} \\
        --aln_mapq ${params.genes_aln_mapq} \\
        --aln_readq ${params.aln_readq} \\
        --aln_cov ${params.aln_cov} \\
        --remove_bt2_index \\
        --num_cores ${task.cpus} \\
        .
    rm -rf ${sample}/bt2_indexes ${sample}/genes/*.bam*
    """
}

process RUN_SNPS {
    tag "${sample}"
    label 'align'
    publishDir "${params.outdir}/samples", mode: 'copy'

    input:
    tuple val(sample), path(fastq_1), path(fastq_2), val(species), path('archives/*')
    path 'db/genomes.tsv'

    output:
    tuple val(sample), path("${sample}/snps")

    script:
    """
    unpack_species.sh repgenome archives db

    midas run_snps \\
        --sample_name ${sample} \\
        -1 ${fastq_1} ${fastq_2 ? "-2 ${fastq_2}" : ''} \\
        --midasdb_name localdb --midasdb_dir db \\
        --species_list ${species.join(',')} --select_threshold=-1 \\
        --aln_speed ${params.aln_speed} \\
        --aln_mode ${params.aln_mode} \\
        --aln_mapid ${params.aln_mapid} \\
        --aln_mapq ${params.snps_aln_mapq} \\
        --aln_readq ${params.aln_readq} \\
        --aln_cov ${params.aln_cov} \\
        --aln_baseq ${params.snps_aln_baseq} \\
        --remove_bt2_index \\
        --num_cores ${task.cpus} \\
        .
    rm -rf ${sample}/bt2_indexes ${sample}/snps/*.bam*
    """
}

process MERGE_SPECIES {
    label 'merge'
    publishDir "${params.outdir}/merged", mode: 'copy'

    input:
    tuple val(samples), path('staged/?/*')
    path 'species_names.tsv'

    output:
    path 'species'

    script:
    """
    link_samples.sh ${samples.join(' ')} > samples.tsv
    midas merge_species --samples_list samples.tsv .
    add_species_names.py species_names.tsv species/*.tsv
    """
}

process MERGE_GENES {
    label 'merge'
    publishDir "${params.outdir}/merged", mode: 'copy'

    input:
    tuple val(samples), path('staged/?/*')
    path 'archives/*'
    path 'db/genomes.tsv'
    path 'species_names.tsv'

    output:
    path 'genes'

    script:
    """
    unpack_species.sh pangenome archives db
    link_samples.sh ${samples.join(' ')} > samples.tsv
    merge.sh genes \\
        --samples_list samples.tsv \\
        --midasdb_name localdb --midasdb_dir db \\
        --genome_depth ${params.merge_genes_min_depth} \\
        --min_copy ${params.merge_genes_min_copy} \\
        --cluster_level_out ${params.merge_genes_cluster_level} \\
        --num_cores ${task.cpus}
    """
}

process MERGE_SNPS {
    label 'merge'
    publishDir "${params.outdir}/merged", mode: 'copy'

    input:
    tuple val(samples), path('staged/?/*')
    path 'archives/*'
    path 'db/genomes.tsv'
    path 'species_names.tsv'

    output:
    path 'snps'

    script:
    """
    unpack_species.sh repgenome archives db
    link_samples.sh ${samples.join(' ')} > samples.tsv
    merge.sh snps \\
        --samples_list samples.tsv \\
        --midasdb_name localdb --midasdb_dir db \\
        --genome_depth ${params.merge_snps_min_depth} \\
        --genome_coverage ${params.merge_snps_min_coverage} \\
        --sample_counts ${params.merge_snps_min_samples} \\
        --num_cores ${task.cpus}
    """
}

// All samples' results as one [names, folders] pair, in a fixed order so that -resume works.
def bySample(results) {
    return results
        .toSortedList { a, b -> a[0] <=> b[0] }
        .filter { rows -> rows }
        .map { rows -> [rows.collect { row -> row[0] }, rows.collect { row -> row[1] }] }
}

def readsRow(row) {
    if (!(row.sample ==~ /[A-Za-z0-9_.-]+/)) {
        error "Sample names may hold only letters, digits, '_', '.' and '-': '${row.sample}'"
    }
    def fastqs = [row.fastq_1, row.fastq_2].findAll()
    if (!row.fastq_1 || fastqs.any { !it.endsWith('.gz') }) {
        error "Sample ${row.sample} needs gzip-compressed FASTQ files in fastq_1 and, if paired, fastq_2"
    }
    return [row.sample, file(row.fastq_1, checkIfExists: true), row.fastq_2 ? file(row.fastq_2, checkIfExists: true) : null]
}

workflow {
    if (!params.input)  error "--input is required: a CSV with columns sample, fastq_1, fastq_2"
    if (!params.db)     error "--db is required: a MIDAS database folder"
    if (!params.outdir) error "--outdir is required"

    def db = file(params.db)

    SPECIES_TABLE(
        file(db.resolve('genomes.tsv.tar.gz'), checkIfExists: true),
        file(db.resolve('metadata.tsv.tar.gz'), checkIfExists: true)
    )

    by_lanes = Channel.fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true, quote: '"')
        .map { row -> readsRow(row) }
        .groupTuple()
        .map { sample, r1, r2 ->
            def mates = r2.findAll()
            if (mates && mates.size() != r1.size()) error "Sample ${sample} mixes single-end and paired-end rows"
            [sample, r1, mates]
        }
        .branch { _sample, r1, _r2 ->
            several: r1.size() > 1
            one: true
        }
    CONCATENATE_LANES(by_lanes.several)
    reads = by_lanes.one
        .map { sample, r1, r2 -> [sample, r1[0], r2 ? r2[0] : []] }
        .mix(CONCATENATE_LANES.out.map { row -> [row[0], row[1], row[2] ?: []] })

    RUN_SPECIES(
        reads,
        SPECIES_TABLE.out.genomes,
        file(db.resolve('markers/phyeco.tar.gz'), checkIfExists: true),
        file(db.resolve('markers_models/phyeco.tar.gz'), checkIfExists: true)
    )
    MERGE_SPECIES(bySample(RUN_SPECIES.out.results), SPECIES_TABLE.out.species)

    detected = RUN_SPECIES.out.profile
        .map { sample, profile ->
            def species = profile.splitCsv(header: true, sep: '\t')
                .findAll { row ->
                    (row.median_marker_coverage as double) >= (params.min_marker_coverage as double) &&
                    (row.unique_fraction_covered as double) >= (params.min_unique_fraction as double)
                }
                .collect { row -> row.species_id }
                .sort()
            if (!species) log.warn "${sample}: no species is covered well enough for gene or SNV profiling"
            [sample, species]
        }
        .filter { _sample, species -> species }

    if (params.run_genes) {
        pangenome = { id -> db.resolve("pangenomes/${id}.tar.gz") }
        RUN_GENES(
            reads.join(detected).map { sample, r1, r2, ids -> [sample, r1, r2, ids, ids.collect(pangenome)] },
            SPECIES_TABLE.out.genomes
        )
        MERGE_GENES(
            bySample(RUN_GENES.out),
            detected.flatMap { _sample, ids -> ids }.unique().map(pangenome).toSortedList(),
            SPECIES_TABLE.out.genomes,
            SPECIES_TABLE.out.species
        )
    }

    if (params.run_snps) {
        representatives = SPECIES_TABLE.out.species.map { table ->
            table.splitCsv(header: true, sep: '\t').collectEntries { row -> [row.species_id, row.representative] }
        }
        repgenomes = detected.combine(representatives).map { sample, ids, rep ->
            [sample, ids, ids.collect { id -> db.resolve("gene_annotations/${id}/${rep[id]}.tar.gz") }]
        }
        RUN_SNPS(reads.join(repgenomes), SPECIES_TABLE.out.genomes)
        MERGE_SNPS(
            bySample(RUN_SNPS.out),
            repgenomes.flatMap { _sample, _ids, archives -> archives }.unique().toSortedList(),
            SPECIES_TABLE.out.genomes,
            SPECIES_TABLE.out.species
        )
    }
}
