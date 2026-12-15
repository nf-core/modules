// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process QUALIMAP_RNASEQ {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path,
        gtf: Path,
        qualimap_rnaseq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file(prefix),
    )

    script:
    def args = qualimap_rnaseq_args ?: ''
    prefix = output_prefix ?: id
    def paired_end = single_end ? '' : '-pe'
    def memory = "${(task.memory.toMega() * 0.8).intValue()}M"

    """
    unset DISPLAY
    mkdir -p tmp
    export _JAVA_OPTIONS=-Djava.io.tmpdir=./tmp
    qualimap \\
        --java-mem-size=${memory} \\
        rnaseq \\
        ${args} \\
        -bam ${bam} \\
        -gtf ${gtf} \\
        ${paired_end} \\
        -outdir ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    """
}
