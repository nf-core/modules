// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process QUANTMSUTILS_MZMLSTATISTICS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        ms_file: Path,
        quantmsutils_mzmlstatistics_args: String?
    )

    output:
    record(
        id: id,
        ms_statistics: file("*_ms_info.parquet"),
        ms2_statistics: file("*_ms2_info.parquet", optional: true),
        feature_statistics: file("*_feature_info.parquet", optional: true),
        log: file("*.log"),
    )

    script:
    def args = quantmsutils_mzmlstatistics_args ?: ''
    """
    quantmsutilsc mzmlstats \\
        --ms_path "${ms_file}" \\
        ${args} \\
        2>&1 | tee ${ms_file.baseName}_mzml_statistics.log
    """

    stub:
    """
    touch "${id}_ms_info.parquet"
    touch "${id}_ms2_info.parquet"
    touch "${id}_feature_info.parquet"
    touch "${ms_file.baseName}_mzml_statistics.log"
    """
}
