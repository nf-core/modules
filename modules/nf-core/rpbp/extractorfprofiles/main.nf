// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RPBP_EXTRACTORFPROFILES {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        lengths_offsets: Path,
        orfs_genomic_bed: Path,
        exons_bed: Path,
        rpbp_extractorfprofiles_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        profiles: file("${prefix}.mtx.gz"),
    )

    script:
    def args = rpbp_extractorfprofiles_args ?: ''
    prefix = output_prefix ?: "${id}.profiles"
    """
    LENGTHS=\$(tail -n +2 ${lengths_offsets} | cut -f1 | tr '\\n' ' ')
    OFFSETS=\$(tail -n +2 ${lengths_offsets} | cut -f2 | tr '\\n' ' ')

    extract-orf-profiles \\
        ${bam} \\
        ${orfs_genomic_bed} \\
        ${exons_bed} \\
        ${prefix}.mtx.gz \\
        --lengths \$LENGTHS \\
        --offsets \$OFFSETS \\
        --num-cpus ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}.profiles"
    """
    echo "" | gzip > ${prefix}.mtx.gz
    """
}
