// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQ2HLA {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        seq2hla_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        class1_bowtielog: file("*ClassI-class.bowtielog"),
        class1_expression: file("*ClassI-class.expression"),
        class1_genotype_2d: file("*ClassI-class.HLAgenotype2digits"),
        class1_genotype_4d: file("*ClassI-class.HLAgenotype4digits"),
        class1_nonclass_bowtielog: file("*ClassI-nonclass.bowtielog"),
        class1_nonclass_expression: file("*ClassI-nonclass.expression"),
        class1_nonclass_genotype_2d: file("*ClassI-nonclass.HLAgenotype2digits"),
        class1_nonclass_genotype_4d: file("*ClassI-nonclass.HLAgenotype4digits"),
        class2_bowtielog: file("*ClassII.bowtielog"),
        class2_expression: file("*ClassII.expression"),
        class2_genotype_2d: file("*ClassII.HLAgenotype2digits"),
        class2_genotype_4d: file("*ClassII.HLAgenotype4digits"),
        ambiguity: file("*.ambiguity", optional: true),
    )

    script:
    def args = seq2hla_args ?: ''
    def prefix = output_prefix ?: id
    """
    [ ! -f  ${prefix}_1.fastq.gz ] && ln -sf ${reads[0]} ${prefix}_1.fastq.gz
    [ ! -f  ${prefix}_2.fastq.gz ] && ln -sf ${reads[1]} ${prefix}_2.fastq.gz

    seq2HLA \\
        -1 ${prefix}_1.fastq.gz \\
        -2 ${prefix}_2.fastq.gz \\
        -r ${prefix} \\
        -p ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}-ClassI-class.HLAgenotype2digits
    touch ${prefix}-ClassII.HLAgenotype2digits
    touch ${prefix}-ClassI-class.HLAgenotype4digits
    touch ${prefix}-ClassII.HLAgenotype4digits
    touch ${prefix}-ClassI-class.bowtielog
    touch ${prefix}-ClassII.bowtielog
    touch ${prefix}-ClassI-class.expression
    touch ${prefix}-ClassII.expression
    touch ${prefix}-ClassI-nonclass.HLAgenotype2digits
    touch ${prefix}-ClassI-nonclass.HLAgenotype4digits
    touch ${prefix}-ClassI-nonclass.bowtielog
    touch ${prefix}-ClassI-nonclass.expression
    touch ${prefix}.ambiguity
    """
}
