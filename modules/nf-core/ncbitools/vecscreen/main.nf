// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NCBITOOLS_VECSCREEN {
    tag id
    label 'process_single'

    container 'docker.io/biocontainers/ncbi-tools-bin:6.1.20170106-6-deb_cv2'

    input:
    record(
        id: String,
        fasta_file: Path,
        adapters_database_directory: Path,
        ncbitools_vecscreen_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vecscreen_output: file("${prefix}.vecscreen.out"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("The VecScreen module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = ncbitools_vecscreen_args ?: ''
    prefix = output_prefix ?: id

    """
    DB=`find -L ${adapters_database_directory} -maxdepth 1 -name "*.nin" | sed 's/\\.nin\$//'`
    vecscreen -d \$DB ${args} -i ${fasta_file} -o ${prefix}.vecscreen.out
    """

    stub:
    prefix = output_prefix ?: id

    """
    touch ${prefix}.vecscreen.out
    """
}
