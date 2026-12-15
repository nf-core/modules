// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARSESDRF_CONVERT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sdrf: Path,
        fasta: Path?,
        raw_folder: String?,
        format: String,
        parsesdrf_convert_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mhcquant: tuple(file("${prefix}_samplesheet.tsv", optional: true), file("${prefix}_presets.tsv", optional: true)),
        openms: tuple(file("${prefix}_samplesheet.tsv", optional: true), file("${prefix}_experimental_design.tsv", optional: true)),
        maxquant: tuple(file("${prefix}.xml", optional: true), file("${prefix}_design.txt", optional: true)),
        msstats: file("${prefix}.csv", optional: true),
        normalyzerde: tuple(file("${prefix}_design.csv", optional: true), file("${prefix}_comparisons.csv", optional: true)),
        diann: tuple(file("${prefix}.cfg", optional: true), file("${prefix}_design.tsv", optional: true)),
    )

    script:
    prefix = output_prefix ?: id
    def args = parsesdrf_convert_args ?: ''
    def output_args = ''
    def post = ''

    if (format == 'mhcquant') {
        output_args = "-os ${prefix}_samplesheet.tsv -op ${prefix}_presets.tsv"
    }
    else if (format == 'openms') {
        // convert-openms writes openms.tsv + (optionally) experimental_design.tsv
        post = "mv openms.tsv ${prefix}_samplesheet.tsv ; [ -f experimental_design.tsv ] && mv experimental_design.tsv ${prefix}_experimental_design.tsv || true"
    }
    else if (format == 'maxquant') {
        if (!fasta || !raw_folder) {
            error("PARSESDRF_CONVERT: format 'maxquant' requires both `fasta` (path) and `raw_folder` (string) inputs")
        }
        // fasta is staged into the work dir; raw_folder is a literal string embedded into mqpar.xml's <filePaths>
        output_args = "-f ${fasta} -r ${raw_folder} -o1 ${prefix}.xml -o2 ${prefix}_design.txt"
    }
    else if (format == 'msstats') {
        output_args = "-o ${prefix}.csv"
    }
    else if (format == 'normalyzerde') {
        output_args = "-o ${prefix}_design.csv -oc ${prefix}_comparisons.csv"
    }
    else if (format == 'diann') {
        // convert-diann writes diann_config.cfg + diann_design.tsv with fixed names
        post = "mv diann_config.cfg ${prefix}.cfg && mv diann_design.tsv ${prefix}_design.tsv"
    }
    else {
        error("PARSESDRF_CONVERT: unsupported format '${format}' (expected one of: mhcquant, openms, maxquant, msstats, normalyzerde, diann)")
    }

    """
    parse_sdrf convert-${format} \\
        -s ${sdrf} \\
        ${output_args} \\
        ${args}
    ${post}
    """

    stub:
    prefix = output_prefix ?: id
    def stub_files
    if (format == 'mhcquant') {
        stub_files = ["${prefix}_samplesheet.tsv", "${prefix}_presets.tsv"]
    }
    else if (format == 'openms') {
        stub_files = ["${prefix}_samplesheet.tsv", "${prefix}_experimental_design.tsv"]
    }
    else if (format == 'maxquant') {
        stub_files = ["${prefix}.xml", "${prefix}_design.txt"]
    }
    else if (format == 'msstats') {
        stub_files = ["${prefix}.csv"]
    }
    else if (format == 'normalyzerde') {
        stub_files = ["${prefix}_design.csv", "${prefix}_comparisons.csv"]
    }
    else if (format == 'diann') {
        stub_files = ["${prefix}.cfg", "${prefix}_design.tsv"]
    }
    else {
        error("PARSESDRF_CONVERT: unsupported format '${format}'")
    }
    def touches = stub_files.collect { f -> "touch ${f}" }.join('\n    ')
    """
    ${touches}
    """
}
