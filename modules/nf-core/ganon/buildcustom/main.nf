// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GANON_BUILDCUSTOM {
    tag id
    label 'process_high'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        input_tsv: Path?,
        taxonomy_files: List<Path>?,
        genome_size_files: List<Path>?,
        ganon_buildcustom_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db: files("*.{hibf,ibf,tax}"),
        info: file("*.info.tsv", optional: true),
    )

    script:
    def args = ganon_buildcustom_args ?: ''
    def prefix = output_prefix ?: id
    def input_cmd = input_tsv ? "--input-file ${input_tsv}" : "--input ${input.join(' ')}"
    def taxonomy_args = taxonomy_files ? "--taxonomy-files ${taxonomy_files.join(' ')}" : ""
    def genome_size_args = genome_size_files ? "--genome-size-files ${genome_size_files.join(' ')}" : ""
    """
    ganon \\
        build-custom \\
        --threads ${task.cpus} \\
        ${input_cmd} \\
        --db-prefix ${prefix} \\
        ${taxonomy_args} \\
        ${genome_size_args} \\
        ${args}

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.hibf
    touch ${prefix}.tax
    touch ${prefix}.info.tsv

    """
}
