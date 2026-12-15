// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CONCOCT_CONCOCTCOVERAGETABLE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        bamfiles: List<Path>,
        baifiles: Set<Path>,
        concoct_concoctcoveragetable_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = concoct_concoctcoveragetable_args ?: ''
    def prefix = output_prefix ?: id
    """
    concoct_coverage_table.py \\
        ${args} \\
        ${bed} \\
        ${bamfiles.join(' ')} \\
        > ${prefix}.tsv

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv

    """
}
