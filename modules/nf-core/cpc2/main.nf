// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CPC2 {
    tag id
    label 'process_single'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        cpc2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
    )

    script:
    def prefix = output_prefix ?: id

    """
    CPC2.py \\
       -i ${fasta} \\
       -o ${prefix} \\
    ${cpc2_args ?: ''}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo ${cpc2_args ?: ''}
    touch ${prefix}.txt
    """
}
