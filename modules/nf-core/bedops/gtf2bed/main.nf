// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDOPS_GTF2BED {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: Path,
        gtf2bed_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file('*.bed'),
    )

    script:
    def prefix = output_prefix ?: gtf.baseName
    """
    cat \\
    ${gtf} \\
    | gtf2bed \\
    ${gtf2bed_args ?: ''} \\
    --attribute-key=exon_id \\
    > ${prefix}.bed
    """

    stub:
    def prefix = output_prefix ?: gtf.baseName
    """
    touch ${prefix}.bed
    """
}
