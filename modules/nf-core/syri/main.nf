// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SYRI {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        infile: Path,
        query_fasta: Path,
        reference_fasta: Path,
        file_type: String,
        syri_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        syri: file("*.syri.out", optional: true),
        error: file("*.error.log", optional: true),
    )

    script:
    def args = syri_args ?: ''
    def prefix = output_prefix ?: id
    if (!(file_type in ['T', 'S', 'B', 'P'])) {
        error("File type should be one of [ 'T', 'S', 'B', 'P' ]")
    }
    """
    syri \\
        -c ${infile} \\
        -q ${query_fasta} \\
        -r ${reference_fasta} \\
        -F ${file_type} \\
        ${args} \\
        --prefix ${prefix} \\
        2>| >(tee "${prefix}.error.log" >&2) \\
        || echo "Errors from syri printed to ${prefix}.error.log"

    [ -f "${prefix}.syri.out" ] \\
        && rm "${prefix}.error.log" \\
        || echo 'Syri failed and no syri.out file was created'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.syri.out
    """
}
