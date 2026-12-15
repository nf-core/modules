// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_MTX2H5AD {

    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        inputs: List<Path>,
        txp2gene: Path?,
        input_type: String,
        aligner: String,
        kb_workflow: String,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/mtx2h5ad.py", checkIfExists: true), 'mtx2h5ad.py'

    output:
    record(
        id: id,
        h5ad: file("${prefix}.h5ad"),
    )

    script:
    prefix = output_prefix ?: id
    def aligner_name = (aligner in ['cellranger', 'cellrangerarc', 'cellrangermulti']) ? 'cellranger' : aligner
    """
    ./mtx2h5ad.py '${aligner_name}' '${inputs.join(' ')}' '${prefix}.h5ad' '${id}' '${input_type}' '${txp2gene?.name ?: ''}' '${kb_workflow}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.h5ad
    """
}
