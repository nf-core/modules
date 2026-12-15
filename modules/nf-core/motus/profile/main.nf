// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MOTUS_PROFILE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        db: Path?,
        motus_profile_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        out: file("*.out"),
        bam: file("*.bam", optional: true),
        mgc: file("*.mgc", optional: true),
        log: file("*.log"),
    )

    script:
    def args = motus_profile_args ?: ''
    def prefix = output_prefix ?: id
    def inputs = reads[0].extension == 'bam'
        ? "-i ${reads.join(' ')}"
        : reads[0].extension == 'mgc'
            ? "-m ${reads.join(' ')}"
            : single_end
                ? "-s ${reads.join(' ')}"
                : "-f ${reads[0]} -r ${reads[1]}"
    def refdb = db ? "-db ${db}" : ""
    """
    motus profile \\
        ${args} \\
        ${inputs} \\
        ${refdb} \\
        -t ${task.cpus} \\
        -n ${prefix} \\
        -o ${prefix}.out \\
        2>| >(tee ${prefix}.log >&2)
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.out
    touch ${prefix}.log
    """
}
