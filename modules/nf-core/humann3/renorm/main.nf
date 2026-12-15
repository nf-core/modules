// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HUMANN3_RENORM {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        humann3_renorm_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        renorm: file("*_renorm.tsv.gz"),
    )

    script:
    def args = humann3_renorm_args ?: ''
    def prefix = output_prefix ?: id
    """
    if [[ ${input} == *.gz ]]; then
        gunzip -c ${input} > input.tsv
    else
        mv ${input} input.tsv
    fi

    humann_renorm_table \\
        --input input.tsv \\
        --output ${prefix}_renorm.tsv \\
        ${args}

    gzip -n ${prefix}_renorm.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}_renorm.tsv.gz
    """
}
