// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process DEML {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dc/dc7f9d046e3e3489ee83b9884cedaac99f2563dd9858a81e1987c29f02d4b108/data'
        : 'community.wave.seqera.io/library/deml:1.2.1--e09fbe085c9d603b'}"

    input:
    tuple val(meta), path(reads, arity: '1..2'), path(index_reads, arity: '0..2'), path(index_file)

    output:
    tuple val(meta), path("${prefix}.bam")                        , emit: bam              , optional: true
    tuple val(meta), path("${prefix}_*_r{1,2}.fq.gz")             , emit: fastq            , optional: true
    tuple val(meta), path("${prefix}_*_r{1,2}.fail.fq.gz")        , emit: fastq_fail       , optional: true
    tuple val(meta), path("${prefix}_*_i{1,2}.fq.gz")             , emit: index_fastq      , optional: true
    tuple val(meta), path("${prefix}_*_i{1,2}.fail.fq.gz")        , emit: index_fastq_fail , optional: true
    tuple val(meta), path("unassigned/${prefix}_unknown_*.fq.gz") , emit: unassigned       , optional: true
    tuple val(meta), path("${prefix}.summary.txt")                , emit: summary
    tuple val(meta), path("${prefix}.error.txt")                  , emit: error
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    tuple val("${task.process}"), val('deml'), val('1.2.1'), emit: versions_deml, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    def is_bam = reads.size() == 1 && reads[0].name ==~ /.*\.(bam|sam|cram)$/
    if (is_bam) {
        if (index_reads) {
            error("DEML: with BAM/SAM/CRAM input the index sequences are read from the BAM tags, do not provide index read files")
        }
        if ("${reads[0]}" == "${prefix}.bam") {
            error("DEML: input and output names are the same, set prefix in module configuration to disambiguate!")
        }
        """
        deML \\
            ${args} \\
            -t ${task.cpus} \\
            -i ${index_file} \\
            -s ${prefix}.summary.txt \\
            -e ${prefix}.error.txt \\
            -o ${prefix}.bam \\
            ${reads[0]}
        """
    } else {
        if (!index_reads) {
            error("DEML: FASTQ input needs one or two FASTQ files with the index reads")
        }
        def reverse = reads.size() == 2 ? "-r ${reads[1]}" : ''
        def index2  = index_reads.size() == 2 ? "-if2 ${index_reads[1]}" : ''
        // deML writes reads matching no sample as sample "unknown"; keep them out of the per-sample globs
        """
        deML \\
            ${args} \\
            -t ${task.cpus} \\
            -i ${index_file} \\
            -s ${prefix}.summary.txt \\
            -e ${prefix}.error.txt \\
            -f ${reads[0]} \\
            ${reverse} \\
            -if1 ${index_reads[0]} \\
            ${index2} \\
            -o ${prefix}

        for file in ${prefix}_unknown_*.fq.gz; do
            [ -e "\${file}" ] || continue
            if [[ "\${file}" != *.fail.fq.gz ]] && [ "\$(gzip -cd "\${file}" | wc -c)" -eq 0 ]; then
                rm "\${file}"
            else
                mkdir -p unassigned
                mv "\${file}" unassigned/
            fi
        done
        """
    }

    stub:
    prefix     = task.ext.prefix ?: "${meta.id}"
    def is_bam = reads.size() == 1 && reads[0].name ==~ /.*\.(bam|sam|cram)$/
    def mates  = reads.size() == 2 ? 'r1 r2' : 'r1'
    def idx    = index_reads.size() == 2 ? 'i1 i2' : 'i1'
    """
    touch ${prefix}.summary.txt
    touch ${prefix}.error.txt
    if [[ "${is_bam}" == "true" ]]; then
        touch ${prefix}.bam
    else
        for sample in \$(grep -v '^#' ${index_file} | awk 'NF { print \$NF }'); do
            for read in ${mates} ${idx}; do
                echo "" | gzip > ${prefix}_\${sample}_\${read}.fq.gz
                echo "" | gzip > ${prefix}_\${sample}_\${read}.fail.fq.gz
            done
        done
        mkdir -p unassigned
        for read in ${mates} ${idx}; do
            echo "" | gzip > unassigned/${prefix}_unknown_\${read}.fail.fq.gz
        done
    fi
    """
}
