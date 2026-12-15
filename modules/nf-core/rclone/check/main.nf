// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RCLONE_CHECK {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        source: String,
        destination: String,
        rclone_config: Path?,
        rclone_check_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        combined: file("${prefix}.combined.txt", optional: true),
        differ: file("${prefix}.differ.txt", optional: true),
        missing_on_dst: file("${prefix}.missing_on_dst.txt", optional: true),
        missing_on_src: file("${prefix}.missing_on_src.txt", optional: true),
        match: file("${prefix}.match.txt", optional: true),
        error: file("${prefix}.error.txt", optional: true),
        exit_code: file("${prefix}.exit_code.txt", optional: true),
    )

    script:
    def args = rclone_check_args ?: ''
    prefix = output_prefix ?: id
    def configArg = rclone_config ? "--config ${rclone_config}" : ''

    def sourceString = source
    def normalizedSource = sourceString.replaceFirst('^([a-zA-Z][a-zA-Z0-9+.-]*)://', '$1:')
    def sourceHttpUrlArg = ''

    if (sourceString ==~ /^https?:\/\/.*/) {
        if (!(sourceString ==~ /^(https?:\/\/[^\/]+)(\/.*)?$/)) {
            error("Invalid HTTP(S) source '${sourceString}' for sample '${id}'.")
        }
        sourceHttpUrlArg = "--http-url '${sourceString.replaceFirst(/^(https?:\/\/[^\/]+)(\/.*)?$/, '$1')}'"
        normalizedSource = ":http:${(sourceString.replaceFirst(/^(https?:\/\/[^\/]+)(\/.*)?$/, '$2') ?: '/').replaceFirst('^/', '')}"
    }

    """
    touch \\
        ${prefix}.combined.txt \\
        ${prefix}.differ.txt \\
        ${prefix}.missing_on_dst.txt \\
        ${prefix}.missing_on_src.txt \\
        ${prefix}.match.txt \\
        ${prefix}.error.txt

    rclone check ${configArg} \\
        ${sourceHttpUrlArg} \\
        ${args} \\
        --combined ${prefix}.combined.txt \\
        --differ ${prefix}.differ.txt \\
        --missing-on-dst ${prefix}.missing_on_dst.txt \\
        --missing-on-src ${prefix}.missing_on_src.txt \\
        --match ${prefix}.match.txt \\
        --error ${prefix}.error.txt \\
        --checkers ${task.cpus} \\
        "${normalizedSource}" \\
        ${destination} \\
        && echo 0 > ${prefix}.exit_code.txt \\
        || echo \$? > ${prefix}.exit_code.txt

    sort -k2 ${prefix}.combined.txt -o ${prefix}.combined.txt
    sort ${prefix}.differ.txt -o ${prefix}.differ.txt
    sort ${prefix}.missing_on_dst.txt -o ${prefix}.missing_on_dst.txt
    sort ${prefix}.missing_on_src.txt -o ${prefix}.missing_on_src.txt
    sort ${prefix}.match.txt -o ${prefix}.match.txt
    sort ${prefix}.error.txt -o ${prefix}.error.txt

    # Do not emit empty output files
    for f in *.txt; do
        [ -s "\$f" ] || rm -f "\$f"
    done
    """

    stub:
    prefix = output_prefix ?: id

    """
    touch \\
        ${prefix}.combined.txt \\
        ${prefix}.differ.txt \\
        ${prefix}.missing_on_dst.txt \\
        ${prefix}.missing_on_src.txt \\
        ${prefix}.match.txt \\
        ${prefix}.error.txt
    """
}
