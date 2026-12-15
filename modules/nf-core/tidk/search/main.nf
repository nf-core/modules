// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TIDK_SEARCH {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        string: String,
        tidk_search_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv", optional: true),
        bedgraph: file("*.bedgraph", optional: true),
    )

    script:
    def args = tidk_search_args ?: ''
    def prefix = output_prefix ?: id
    """
    tidk \\
        search \\
        --string ${string} \\
        --output ${prefix} \\
        --dir tidk \\
        ${args} \\
        ${fasta}

    mv \\
        tidk/${prefix}_telomeric_repeat_windows.tsv \\
        ${prefix}.tsv \\
        || echo "TSV file was not produced"

    mv \\
        tidk/${prefix}_telomeric_repeat_windows.bedgraph \\
        ${prefix}.bedgraph \\
        || echo "BEDGRAPH file was not produced"

    """

    stub:
    def args = tidk_search_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("--extension bedgraph") ? 'bedgraph' : 'tsv'
    """
    touch ${prefix}.${extension}

    """
}
