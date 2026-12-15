// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DNAAPLER_ALL {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        assembly: Path,
        ignore: Path?,
        custom_db: Path?,
        dnaapler_all_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("${prefix}_reoriented.fasta"),
        gfa: file("${prefix}_reoriented.gfa", optional: true),
        summary: file("${prefix}_all_reorientation_summary.tsv"),
        hits: file("${prefix}_MMseqs2_output.txt", optional: true),
        log: file("${prefix}.log"),
    )

    script:
    def args = dnaapler_all_args ?: ''
    prefix = output_prefix ?: id
    // dnaapler only treats --ignore as a file if the value contains '/' or a '.'
    def ignore_arg = ignore ? "--ignore ./${ignore}" : ''
    def custom_db_arg = custom_db ? "--custom_db ${custom_db}" : ''
    """
    dnaapler all \\
        --input ${assembly} \\
        --output ${prefix}_dnaapler \\
        --prefix ${prefix} \\
        --threads ${task.cpus} \\
        ${ignore_arg} \\
        ${custom_db_arg} \\
        ${args}

    mv ${prefix}_dnaapler/${prefix}_reoriented.fasta .
    mv ${prefix}_dnaapler/${prefix}_all_reorientation_summary.tsv .
    mv ${prefix}_dnaapler/dnaapler_*.log ${prefix}.log
    # Not produced for a GFA without circular contigs (no MMseqs2 search is run)
    if [ -f ${prefix}_dnaapler/${prefix}_MMseqs2_output.txt ]; then
        mv ${prefix}_dnaapler/${prefix}_MMseqs2_output.txt .
    fi
    if [ -f ${prefix}_dnaapler/${prefix}_reoriented.gfa ]; then
        mv ${prefix}_dnaapler/${prefix}_reoriented.gfa .
    fi
    """

    stub:
    def args = dnaapler_all_args ?: ''
    prefix = output_prefix ?: id
    def is_gfa = assembly.name ==~ /.*\.gfa(\.(gz|bz2|xz))?$/
    """
    echo "${args}"

    touch ${prefix}_reoriented.fasta
    ${is_gfa ? "touch ${prefix}_reoriented.gfa" : ''}
    touch ${prefix}_all_reorientation_summary.tsv
    touch ${prefix}_MMseqs2_output.txt
    touch ${prefix}.log
    """
}
