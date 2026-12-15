// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ISMAPPER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Set<Path>,
        reference: Path,
        query: Path,
        ismapper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: files("results/*"),
    )

    script:
    def args = ismapper_args ?: ''
    """
    ismap \\
        ${args} \\
        --t ${task.cpus} \\
        --output_dir results \\
        --queries ${query} \\
        --reference ${reference} \\
        --reads ${reads.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p results/${prefix}

    touch results/${prefix}/${prefix}_left_final.fastq
    """
}
