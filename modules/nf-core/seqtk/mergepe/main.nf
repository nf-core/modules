// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQTK_MERGEPE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        seqtk_mergepe_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: file("*.fastq.gz"),
    )

    script:
    def args = seqtk_mergepe_args ?: ''
    def prefix = output_prefix ?: id
    if (single_end) {
        """
        ln -s ${reads.join(' ')} ${prefix}.fastq.gz
        """
    }
    else {
        """
        seqtk \\
            mergepe \\
            ${args} \\
            ${reads.join(' ')} \\
            | gzip -n >> ${prefix}.fastq.gz
        """
    }

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.fastq.gz
    """
}
