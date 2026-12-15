// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NUCMER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        ref: Path,
        query: Path,
        nucmer_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        delta: file("*.delta"),
        coords: file("*.coords"),
    )

    script:
    def args = nucmer_args ?: ''
    def prefix = output_prefix ?: id
    def is_compressed_ref = ref.getName().endsWith(".gz") ? true : false
    def is_compressed_query = query.getName().endsWith(".gz") ? true : false
    def fasta_name_ref = ref.getName().replace(".gz", "")
    def fasta_name_query = query.getName().replace(".gz", "")
    """
    if [ "${is_compressed_ref}" == "true" ]; then
        gzip -c -d ${ref} > ${fasta_name_ref}
    fi
    if [ "${is_compressed_query}" == "true" ]; then
        gzip -c -d ${query} > ${fasta_name_query}
    fi

    nucmer \\
        -p ${prefix} \\
        --coords \\
        ${args} \\
        ${fasta_name_ref} \\
        ${fasta_name_query}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.delta
    touch ${prefix}.coords
    """
}
