// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLRANGERATAC_MKFASTQ {
    tag "mkfastq"
    label 'process_medium'

    container "quay.io/nf-core/cellranger-atac-mkfastq:2.1.0"

    input:
    record(
        id: String,
        bcl: Path,
        csv: Path,
        cellrangeratac_mkfastq_args: String?
    )

    output:
    record(
        id: id,
        fastq: files("${bcl.simpleName}/outs/fastq_path/*.fastq.gz"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGERATAC_MKFASTQ module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }

    def args = cellrangeratac_mkfastq_args ?: ''
    """
    cellranger-atac mkfastq --id=${bcl.simpleName} \
        --run=${bcl} \
        --csv=${csv} \
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGERATAC_MKFASTQ module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }

    """
    mkdir -p "${bcl.simpleName}/outs/fastq_path/"
    echo "" | gzip > ${bcl.simpleName}/outs/fastq_path/fake_file.fastq.gz
    """
}
