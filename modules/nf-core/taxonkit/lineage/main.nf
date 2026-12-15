// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TAXONKIT_LINEAGE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        taxid: String?,
        taxidfile: Path?,
        taxdb: Path,
        taxonkit_lineage_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = taxonkit_lineage_args ?: ''
    def prefix = output_prefix ?: id
    if (!((!taxid && taxidfile) || (taxid && !taxidfile))) {
        error("Provide either taxid or taxidfile, not both")
    }
    """
    taxonkit \\
        lineage \\
        ${args} \\
        --data-dir ${taxdb} \\
        --threads ${task.cpus} \\
        --out-file ${prefix}.tsv \\
        ${taxid ? "<<< '${taxid}'" : "${taxidfile}"}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
