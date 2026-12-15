// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RCLONE_COPY {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        source_path: String,
        destination_path: String,
        filter_file: Path?,
        rclone_config: Path?,
        rclone_copy_args: String?
    )

    output:
    record(
        id: id,
        log: file("*rclone-copy.log"),
    )

    script:
    def args = rclone_copy_args ?: ''
    def configArg = rclone_config ? "--config '${rclone_config}'" : ''
    def transfers = Math.max(1, task.cpus.intdiv(2))
    def checkers = task.cpus

    // Handle HTTP URLs: split into --http-url base and :http:relative_path
    def source_string = source_path
    def rclone_source
    def http_url_arg = ''

    if (source_string ==~ /^https?:\/\/.*/) {
        if (!(source_string ==~ /^(https?:\/\/[^\/]+)(\/.*)?$/)) {
            error("Invalid HTTP(S) source '${source_string}' for sample '${id}'.")
        }
        http_url_arg = "--http-url '${source_string.replaceFirst(/^(https?:\/\/[^\/]+)(\/.*)?$/, '$1')}'"
        rclone_source = ":http:${(source_string.replaceFirst(/^(https?:\/\/[^\/]+)(\/.*)?$/, '$2') ?: '/').replaceFirst('^/', '')}"
    }
    else {
        rclone_source = source_string.replaceFirst('^([a-zA-Z][a-zA-Z0-9+.-]*)://', '$1:')
    }

    """
    rclone ${configArg} copy \\
        ${http_url_arg} \\
        ${args} \\
        --log-file "${id}-rclone-copy.log" \\
        --transfers ${transfers} \\
        --checkers ${checkers} \\
        "${rclone_source}" \\
        "${destination_path}"
    """

    stub:
    """
    touch rclone-copy.log
    """
}
