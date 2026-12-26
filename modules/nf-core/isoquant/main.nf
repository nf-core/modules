process ISOQUANT {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c9/c9ca80cb0d878359b0a2679ef5fd9609c73b756dd1afa2cc5063cbfb0031f279/data':
        'community.wave.seqera.io/library/isoquant:4.2.0--0560faa80218acc3' }"

    input:
    tuple val(meta), path(reads), path(bai)
    tuple val(meta2), path(reference)
    tuple val(meta3), path(gtf)
    tuple val(meta4), path(illumina_bam), path(illumina_bai)

    output:
    tuple val(meta), path("${prefix}"), emit: outdir
    tuple val(meta), path("${prefix}/**/*.summary.html"), emit: summary, optional: true
    tuple val(meta), path("${prefix}/**/*.gene_counts.tsv"), emit: gene_counts, optional: true
    tuple val(meta), path("${prefix}/**/*.transcript_counts.tsv"), emit: transcript_counts, optional: true
    tuple val(meta), path("${prefix}/**/*.discovered_gene_counts.tsv"), emit: discovered_gene_counts, optional: true
    tuple val(meta), path("${prefix}/**/*.discovered_transcript_counts.tsv"), emit: discovered_transcript_counts, optional: true
    tuple val(meta), path("${prefix}/**/*.transcript_models.gtf"), emit: transcript_models, optional: true
    tuple val(meta), path("${prefix}/**/*.polyA_prediction.tsv"), emit: polya_sites, optional: true
    tuple val("${task.process}"), val('isoquant'), eval("NUMBA_CACHE_DIR=\$PWD/.numba_cache isoquant --version | sed 's/IsoQuant //'"), topic: versions, emit: versions_isoquant

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def reads_flag = reads.name.endsWith(".bam") ? (bai ? "--bam" : "--unmapped_bam") : "--fastq"
    def gene_db = gtf ? "--genedb ${gtf}" : ""
    def reads_illumina = illumina_bam ? "--illumina_bam ${illumina_bam}" : ""
    """
    export HOME=\$PWD
    export NUMBA_CACHE_DIR=\$PWD/.numba_cache

    isoquant \\
        $args \\
        --threads $task.cpus \\
        $reads_flag ${reads} \\
        --reference ${reference} \\
        ${gene_db} \\
        ${reads_illumina} \\
        --prefix ${prefix} \\
        --output ${prefix}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export HOME=\$PWD
    export NUMBA_CACHE_DIR=\$PWD/.numba_cache

    echo $args
    mkdir -p ${prefix}/${prefix}
    touch ${prefix}/${prefix}/${prefix}.summary.html
    touch ${prefix}/${prefix}/${prefix}.gene_counts.tsv
    touch ${prefix}/${prefix}/${prefix}.transcript_counts.tsv
    touch ${prefix}/${prefix}/${prefix}.discovered_gene_counts.tsv
    touch ${prefix}/${prefix}/${prefix}.discovered_transcript_counts.tsv
    touch ${prefix}/${prefix}/${prefix}.transcript_models.gtf
    touch ${prefix}/${prefix}/${prefix}.polyA_prediction.tsv
    """
}
