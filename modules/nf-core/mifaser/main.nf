// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MIFASER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        db: Path,
        mifaser_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        multi_ec: file("*multi_ec.tsv"),
        analysis: file("*analysis.tsv"),
        ec_counts: file("*ec_count.tsv"),
    )

    script:
    def args = mifaser_args ?: ''
    def prefix = output_prefix ?: id
    def input_flag = single_end ? "-f" : "-l"
    """
    mifaser \\
        ${args} \\
        ${input_flag} ${reads.join(' ')} \\
        --threads 1 \\
        --cpu ${task.cpus} \\
        --databasefolder \$PWD/${db} \\
        --outputfolder mifaser-${prefix}/

    for suf in multi_ec.tsv analysis.tsv ec_count.tsv; do
        mv mifaser-${prefix}/\${suf} ${prefix}_\${suf}
    done
    """

    stub:
    def args = mifaser_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}
    for suf in multi_ec.tsv analysis.tsv ec_count.tsv; do
        touch ${prefix}_\${suf}
    done
    """
}
