// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process THERMORAWFILEPARSER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        raw: Path,
        thermorawfileparser_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        spectra: file("*.{mzML,mzML.gz,mgf,mgf.gz,parquet,parquet.gz}"),
    )

    script:
    def args = thermorawfileparser_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = args.contains("--format 0") || args.contains("-f 0")
        ? "mgf"
        : args.contains("--format 1") || args.contains("-f 1")
            ? "mzML"
            : args.contains("--format 2") || args.contains("-f 2")
                ? "mzML"
                : args.contains("--format 3") || args.contains("-f 3")
                    ? "parquet"
                    : "mzML"
    suffix = args.contains("--gzip") ? "${suffix}.gz" : "${suffix}"

    """
    ThermoRawFileParser.sh \\
        -i ${raw} \\
        -b ${prefix}.${suffix} \\
        ${args}
    """

    stub:
    def args = thermorawfileparser_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = args.contains("--format 0") || args.contains("-f 0")
        ? "mgf"
        : args.contains("--format 1") || args.contains("-f 1")
            ? "mzML"
            : args.contains("--format 2") || args.contains("-f 2")
                ? "mzML"
                : args.contains("--format 3") || args.contains("-f 3")
                    ? "parquet"
                    : "mzML"
    suffix = args.contains("--gzip") ? "${suffix}.gz" : "${suffix}"

    """
    touch ${prefix}.${suffix}
    """
}
