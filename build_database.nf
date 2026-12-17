// Build a MIDAS v3 database from a collection of genomes, in the layout of the published
// MIDASDBs, so that main.nf --db can take either.
//
// MIDAS's functional annotation of gene families (geNomad, eggNOG, ResFinder, MEfinder) is
// left out. Profiling needs its columns to exist but does not use their values, so they are
// written as missing.

process ASSIGN_IDS {
    publishDir "${params.outdir}", mode: 'copy', pattern: '*.tar.gz'
    publishDir "${params.outdir}", mode: 'copy', pattern: 'markers_models/*'

    input:
    path 'genomes.csv'

    output:
    path 'genomes.tsv', emit: genomes
    path '*.tsv.tar.gz'
    path 'markers_models/phyeco.tar.gz'

    script:
    """
    assign_ids.py genomes.csv
    tar -czf genomes.tsv.tar.gz genomes.tsv
    tar -czf metadata.tsv.tar.gz metadata.tsv
    mkdir markers_models
    tar -czf markers_models/phyeco.tar.gz -C /opt/midas/markers_models phyeco
    """
}

process ANNOTATE_GENOME {
    tag "${genome}"
    cpus 8
    memory { 16.GB * task.attempt }

    input:
    tuple val(genome), path(fasta), val(species_id), val(representative)
    path 'db/genomes.tsv'

    output:
    tuple val(species_id), val(representative), path("${genome}")

    script:
    """
    mkdir -p db/mags/${species_id}
    cp -r /opt/midas/markers_models db/
    ${fasta.name.endsWith('.gz') ? 'gzip -dc' : 'cat'} ${fasta} > db/mags/${species_id}/${genome}.fa

    midasdb="--midasdb_name localdb --midasdb_dir db"
    midas import_genome --genomes ${genome} \$midasdb --debug
    if [ ! -s db/cleaned_imports/${species_id}/${genome}/${genome}.fasta ]; then
        echo "Genome ${genome} has no contigs of at least 1,000 bp, which MIDAS requires" >&2
        exit 1
    fi
    midas annotate_genome --genomes ${genome} \$midasdb --debug -t ${task.cpus}
    midas build_midasdb --generate_gene_feature --genomes ${genome} \$midasdb --debug -t ${task.cpus}
    midas infer_markers --genomes ${genome} \$midasdb --debug -t ${task.cpus}

    mkdir -p ${genome}/markers
    mv db/gene_annotations db/cleaned_imports ${genome}/
    mv db/markers/phyeco ${genome}/markers/
    """
}

process BUILD_MARKERS {
    label 'align'
    publishDir "${params.outdir}/markers", mode: 'copy'

    input:
    path 'genomes/*'
    path 'db/genomes.tsv'

    output:
    path 'phyeco.tar.gz'

    script:
    """
    cp -rL genomes/*/. db/
    midas build_midasdb --build_markerdb --midasdb_name localdb --midasdb_dir db --debug -t ${task.cpus}

    markerless=\$(comm -13 <(cut -f1 db/markers/phyeco/phyeco.map | sort -u) <(tail -n +2 db/genomes.tsv | awk -F'\\t' '\$4 == 1 {print \$2}' | sort -u))
    if [ -n "\$markerless" ]; then
        echo "No marker genes were found in the representative genome of species:" \$markerless "(see genomes.tsv). MIDAS could never detect them, so choose more complete genomes or leave them out." >&2
        exit 1
    fi
    tar -czf phyeco.tar.gz -C db/markers --exclude=temp --exclude='*.log' phyeco
    """
}

process BUILD_PANGENOME {
    tag "${species_id}"
    // MIDAS divides the thread count by 8 to get its concurrency, so fewer than 8 gives zero.
    cpus 8
    memory { 32.GB * task.attempt }
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(species_id), val(representative), path('genomes/*')
    path 'db/genomes.tsv'

    output:
    path "pangenomes/${species_id}.tar.gz"
    path "gene_annotations/${species_id}/${representative}.tar.gz"

    script:
    """
    cp -rL genomes/*/. db/
    options="--species ${species_id} --midasdb_name localdb --midasdb_dir db --debug -t ${task.cpus}"
    midas build_pangenome \$options --recluster

    # This script can exit 0 after failing, so check for the file it leaves on success.
    bash /opt/midas/bin/pipeline.sh ${species_id} \$PWD/db/pangenomes ${task.cpus} ${task.memory.toMega()} /opt/midas/bin
    test -e db/pangenomes/${species_id}/temp/cdhit/PIPELINE_SUCCESS

    midas recluster_centroids \$options
    midas augment_pangenome \$options

    mkdir -p pangenomes/${species_id} gene_annotations/${species_id}
    cp db/pangenomes/${species_id}/centroids.ffn pangenomes/${species_id}/
    for level in 75 99; do
        add_missing_annotation.py \\
            db/pangenomes/${species_id}/augment/clusters_\${level}_info.tsv \\
            > pangenomes/${species_id}/clusters_\${level}_info.tsv
    done
    tar -czf pangenomes/${species_id}.tar.gz -C pangenomes ${species_id}
    tar -czf gene_annotations/${species_id}/${representative}.tar.gz \\
        -C db/gene_annotations/${species_id} ${representative}/${representative}.{fna,ffn,genes}
    """
}

workflow {
    if (!params.genomes) error "--genomes is required: a CSV with columns genome, species, fasta and optionally representative"
    if (!params.outdir)  error "--outdir is required"

    genomes_csv = file(params.genomes, checkIfExists: true)
    ASSIGN_IDS(genomes_csv)

    fastas = Channel.fromPath(genomes_csv)
        .splitCsv(header: true, quote: '"')
        .map { row -> [row.genome, file(row.fasta, checkIfExists: true)] }
    ids = ASSIGN_IDS.out.genomes
        .splitCsv(header: true, sep: '\t')
        .map { row -> [row.genome, row.species, row.representative] }

    ANNOTATE_GENOME(fastas.join(ids, failOnMismatch: true), ASSIGN_IDS.out.genomes)

    BUILD_MARKERS(
        ANNOTATE_GENOME.out
            .filter { _species_id, representative, genome -> genome.name == representative }
            .map { _species_id, _representative, genome -> genome }
            .collect(),
        ASSIGN_IDS.out.genomes
    )
    BUILD_PANGENOME(ANNOTATE_GENOME.out.groupTuple(by: [0, 1]), ASSIGN_IDS.out.genomes)
}
