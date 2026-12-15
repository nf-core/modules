// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TCOFFEE_EXTRACTFROMPDB {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pdb: Path,
        tcoffee_extractfrompdb_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        formatted_pdb: file("${prefix}.pdb"),
    )

    script:
    def args = tcoffee_extractfrompdb_args ?: ''
    prefix = output_prefix ?: id
    """
    export TEMP='./'
    t_coffee -other_pg extract_from_pdb \
        -infile ${pdb} \
        ${args} \
        > "${prefix}.pdb"
    """

    stub:
    prefix = output_prefix ?: id
    """
    # Otherwise, tcoffee will crash when calling its version
    export TEMP='./'
    touch "${prefix}.pdb"
    """
}
