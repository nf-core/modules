// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TAXONKIT_REFORMAT2 {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        taxidfile: Path?,
        taxdb: Path,
        taxid: String?,
        taxonkit_reformat2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}.reformat2.tsv"),
    )

    script:
    def args = taxonkit_reformat2_args ?: ''
    prefix = output_prefix ?: id
    if (!((!taxid && taxidfile) || (taxid && !taxidfile))) {
        error("Give either taxid or taxidfile, not both")
    }
    def input = taxid ? "<<< '${taxid}'" : "\"${taxidfile}\""
    """
    taxonkit \\
        reformat2 \\
        ${args} \\
        --data-dir "${taxdb}" \\
        --threads ${task.cpus} \\
        --out-file "${prefix}.reformat2.tsv" \\
        ${input}
    """

    stub:
    def args = taxonkit_reformat2_args ?: ''
    prefix = output_prefix ?: id
    if (!((!taxid && taxidfile) || (taxid && !taxidfile))) {
        error("Give either taxid or taxidfile, not both")
    }
    """
    echo "${args}"

    touch "${prefix}.reformat2.tsv"
    """
}
