// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KNOTANNOTSV {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        annotsv_tsv: Path,
        knot_out_xl: Boolean,
        knotannotsv_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output_file: file("*.{html,xlsm}"),
    )

    script:
    def args = knotannotsv_args ?: ''
    def prefix = output_prefix ?: id
    def knot_script = knot_out_xl ? 'knotAnnotSV2XL.pl' : 'knotAnnotSV.pl'
    def config_file = "\${CONDA_PREFIX:-/usr/local}/share/knotAnnotSV/config_AnnotSV.yaml"
    """
    # This tool always name outFile based on inFile (eg: sample.tsv -> sample.html)
    # So rename inFile on-the-fly to re-enable control of outName by 'ext.prefix'
    mv ${annotsv_tsv} ${prefix}.tsv

    ${knot_script} \\
        ${args} \\
        --configFile ${config_file} \\
        --annotSVfile ${prefix}.tsv
    """

    stub:
    def args = knotannotsv_args ?: ''
    def prefix = output_prefix ?: id
    def out_file = knot_out_xl ? "${prefix}.xlsm" : "${prefix}.html"
    """
    echo ${args}

    touch ${out_file}
    """
}
