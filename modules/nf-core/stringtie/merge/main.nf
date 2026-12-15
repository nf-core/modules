// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STRINGTIE_MERGE {
    tag id
    label 'process_medium'

    // Note: 2.7X indices incompatible with AWS iGenomes.
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: List<Path>,
        annotation_gtf: Path?,
        stringtie_merge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        merged_gtf: file("${prefix}.gtf"),
    )

    script:
    def args = stringtie_merge_args ?: ''
    prefix = output_prefix ?: id
    def reference = annotation_gtf ? "-G ${annotation_gtf}" : ""
    """
    stringtie \\
        --merge \\
        ${gtf.join(' ')} \\
        ${reference} \\
        -o ${prefix}.gtf \\
        -p ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.gtf
    """
}
