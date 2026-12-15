// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_TX2GENE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: Path,
        quants: Set<Path>,
        quant_type: String,
        gene_id: String,
        extra: String,
        output_prefix: String?
    )

    stage:
    stageAs quants, 'quants/*'
    stageAs file("${moduleDir}/scripts/tx2gene.py", checkIfExists: true), 'tx2gene.py'

    output:
    record(
        id: id,
        tx2gene: file("*tx2gene.tsv"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./tx2gene.py '${gtf.name}' '${quant_type}' '${gene_id}' '${extra}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tx2gene.tsv
    """
}
