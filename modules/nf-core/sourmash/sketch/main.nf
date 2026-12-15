// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SOURMASH_SKETCH {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        library: List<Path>,
        merge_sigs: Boolean,
        sourmash_sketch_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs library, 'library/*'

    output:
    record(
        id: id,
        signatures: file("*.sig"),
    )

    script:
    // required defaults for the tool to run, but can be overridden
    def args = sourmash_sketch_args ?: "dna --param-string 'scaled=1000,k=21,k=31,k=51,abund'"
    def prefix = output_prefix ?: id
    def merge_sigs_cmd = merge_sigs ? "--merge '${prefix}'" : ''
    """
    find -L library/ -type f > library.txt

    sourmash sketch \\
        ${args} \\
        ${merge_sigs_cmd} \\
        --output '${prefix}.sig' \\
        --from-file library.txt
    """

    stub:
    def args = sourmash_sketch_args ?: "dna --param-string 'scaled=1000,k=21,k=31,k=51,abund'"
    def prefix = output_prefix ?: id
    def merge_sigs_cmd = merge_sigs ? "--merge '${prefix}'" : ''
    """
    find -L library/ -type f > library.txt

    echo "sourmash sketch \\
        ${args} \\
        ${merge_sigs_cmd} \\
        --output '${prefix}.sig' \\
        --from-file library.txt"

    touch '${prefix}.sig'
    """
}
