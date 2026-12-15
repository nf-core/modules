// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISCUIT_MERGECG {
    tag id
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        fasta: Path,
        index: Path,
        biscuit_mergecg_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed.gz"),
    )

    script:
    def args = biscuit_mergecg_args ?: ''
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: id
    """
    ln -sf \$(readlink ${fasta}) ${index}/${fasta}

    biscuit mergecg \\
        ${args} \\
        ${index}/${fasta}\\
        ${bed} \\
        | LC_ALL=C sort -k1,1 -k2,2n \\
        | bgzip ${args2} -c > ${prefix}.bed.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.bed.gz
    """
}
