// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process REPEATMODELER_REPEATMODELER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db: List<Path>,
        repeatmodeler_repeatmodeler_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fa"),
        stk: file("*.stk"),
        log: file("*.log"),
    )

    script:
    def args = repeatmodeler_repeatmodeler_args ?: ''
    def prefix = output_prefix ?: id
    def db_name = db[0].baseName
    """
    RepeatModeler \\
        -database ${db_name} \\
        ${args} \\
        -threads ${task.cpus}

    mv ${db_name}-families.fa   ${prefix}.fa
    mv ${db_name}-families.stk  ${prefix}.stk
    mv ${db_name}-rmod.log      ${prefix}.log
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fa
    touch ${prefix}.stk
    touch ${prefix}.log
    """
}
