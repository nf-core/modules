// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LIFTOFF {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        target_fa: Path,
        ref_fa: Path,
        ref_annotation: Path?,
        ref_db: Path?,
        liftoff_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs ref_fa, 'ref/*'

    output:
    record(
        id: id,
        gff3: file("${prefix}.gff3"),
        polished_gff3: file("*.polished.gff3", optional: true),
        unmapped_txt: file("*.unmapped.txt"),
    )

    script:
    def args = liftoff_args ?: ''
    def arg_g = ref_annotation ? "-g ${ref_annotation}" : ''
    def arg_db = ref_db ? "-db ${ref_db}" : ''
    prefix = output_prefix ?: id
    """
    if [[ ${target_fa} == *.gz ]]; then
        zcat ${target_fa} > target.fasta
    fi

    if [[ ${target_fa} != *.gz ]]; then
        ln -s ${target_fa} target.fasta
    fi

    if [[ ${ref_fa} == *.gz ]]; then
        zcat ${ref_fa} > reference.fasta
    fi

    if [[ ${ref_fa} != *.gz  ]]; then
        ln -s ${ref_fa} reference.fasta
    fi

    liftoff \\
        ${arg_g} \\
        ${arg_db} \\
        -p ${task.cpus} \\
        -o "${prefix}.gff3" \\
        -u "${prefix}.unmapped.txt" \\
        ${args} \\
        target.fasta \\
        reference.fasta

    mv \\
        "${prefix}.gff3_polished" \\
        "${prefix}.polished.gff3" \\
        || echo "-polish is absent"
    """

    stub:
    def args = liftoff_args ?: ''
    prefix = output_prefix ?: id
    def touch_polished = args.contains('-polish') ? "touch ${prefix}.polished.gff3" : ''
    """
    touch "${prefix}.gff3"
    touch "${prefix}.unmapped.txt"
    ${touch_polished}
    """
}
