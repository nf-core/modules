// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process IGVREPORTS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sites: Path,
        tracks: List<Path>,
        tracks_indices: Set<Path>,
        fasta: Path?,
        fai: Path?,
        igvreports_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("*.html"),
    )

    script:
    def args = igvreports_args ?: ''
    def prefix = output_prefix ?: id
    def fasta_opt = fasta ? "--fasta ${fasta}" : ""
    // If tracks is not null, create a string of the track paths
    def track_arg = tracks ? "--tracks " + tracks.collect { track -> "${track}" }.join(' ') : ""
    // if "--tracks" is in the args, then add track_string immediately after it in
    // the args string and set the track_arg to ""
    if (args.contains("--tracks") && track_arg) {
        args = args.replace("--tracks", track_arg)
        track_arg = ""
    }

    """
    create_report ${sites} \\
        ${args} \\
        ${fasta_opt} \\
        ${track_arg} \\
        --output ${prefix}_report.html
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_report.html
    """
}
