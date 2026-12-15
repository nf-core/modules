// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LAST_TRAIN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastx: Path,
        index: Path,
        last_train_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        param_file: file("*.train"),
        multiqc: file("*.tsv"),
    )

    script:
    def args = last_train_args ?: ''
    def prefix = output_prefix ?: id
    """
    INDEX_NAME=\$(basename \$(ls ${index}/*.des) .des)

    last-train \\
        ${args} \\
        -P ${task.cpus} \\
        ${index}/\$INDEX_NAME \\
        ${fastx} \\
        > ${prefix}.train

    echo "id\tsubstitution_percent_identity\tlast -t\tlast -a\tlast -A\tlast -b\tlast -B\tlast -S"         > ${prefix}.train.tsv
    printf "\$(basename ${prefix}.train .target.train)\t"                                                 >> ${prefix}.train.tsv
    # Do not take the last 'substitution percent identity' value; it is calculated from a matrix rounded to integers
    grep 'substitution percent identity' ${prefix}.train |
        tail -n 2 | head -n 1 | awk '{print \$5}'                                        | tr '\\n' '\\t' >> ${prefix}.train.tsv
    grep 'last -t' ${prefix}.train | tail -n 1 | awk '{print \$2}'   | sed -e 's/-t//'   | tr '\\n' '\\t' >> ${prefix}.train.tsv
    grep 'last -a' ${prefix}.train | tail -n 1 | awk '{print \$3}'                       | tr '\\n' '\\t' >> ${prefix}.train.tsv
    grep 'last -A' ${prefix}.train | tail -n 1 | awk '{print \$3}'                       | tr '\\n' '\\t' >> ${prefix}.train.tsv
    grep 'last -b' ${prefix}.train | tail -n 1 | awk '{print \$3}'                       | tr '\\n' '\\t' >> ${prefix}.train.tsv
    grep 'last -B' ${prefix}.train | tail -n 1 | awk '{print \$3}'                       | tr '\\n' '\\t' >> ${prefix}.train.tsv
    grep 'last -S' ${prefix}.train | tail -n 1 | awk '{print \$3}'                                        >> ${prefix}.train.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.train
    touch ${prefix}.train.tsv
    """
}
