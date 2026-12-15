// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MSISENSORPRO_BASELINE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        list: Path,
        pro_all_files: List<Path>,
        msisensorpro_baseline_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs pro_all_files, 'pro_all/*'

    output:
    record(
        id: id,
        baseline: file("${prefix}.baseline"),
    )

    script:
    def args = msisensorpro_baseline_args ?: ''
    prefix = output_prefix ?: id
    """
    # Build the configure file consumed by `msisensor-pro baseline -i`:
    #   one row per normal sample, columns: <sample_name>\\t<path_to_*_all>
    # Sample names are derived from each file's basename with the "_all" suffix stripped.
    touch configure.txt
    for f in pro_all/*_all; do
        [ -e "\$f" ] || continue
        name=\$(basename "\$f" _all)
        printf '%s\\t%s\\n' "\$name" "\$f" >> configure.txt
    done

    msisensor-pro \\
        baseline \\
        -d ${list} \\
        -i configure.txt \\
        -o ${prefix}.baseline \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.baseline
    """
}
