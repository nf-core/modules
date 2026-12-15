// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEDUP {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        dedup_args: String?,
        output_prefix: String?
    )

    output:
    // _rmdup is hardcoded output from dedup
    record(
        id: id,
        bam: file("${prefix}.bam"),
        json: file("${prefix}.json"),
        hist: file("${prefix}.hist"),
        log: file("${prefix}.log"),
    )

    script:
    def args = dedup_args ?: ''
    prefix = output_prefix ?: id
    def bam_prefix = bam.baseName
    """
    dedup \\
        -Xmx${task.memory.toGiga()}g  \\
        -i ${bam} \\
        -o . \\
        ${args}

    mv ${bam_prefix}_rmdup.bam ${prefix}.bam
    mv *.json ${prefix}.json
    mv *.hist ${prefix}.hist
    mv *.log ${prefix}.log
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.json
    touch ${prefix}.hist
    touch ${prefix}.log
    touch ${prefix}.bam
    """
}
