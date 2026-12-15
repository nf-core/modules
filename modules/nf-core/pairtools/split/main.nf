// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PAIRTOOLS_SPLIT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pairs: Path,
        pairtools_split_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pairs: file("*.split.pairs.gz"),
        bam: file("*.bam", optional: true),
    )

    script:
    def args = pairtools_split_args ?: ''
    def prefix = output_prefix ?: id
    """
    export MPLCONFIGDIR=tmp
    pairtools split \
        --nproc-in ${task.cpus} --nproc-out ${task.cpus} \
        --output-pairs ${prefix}.split.pairs.gz \
        ${args} \
        ${pairs}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    export MPLCONFIGDIR=tmp
    echo "" | gzip > ${prefix}.split.pairs.gz
    """
}
