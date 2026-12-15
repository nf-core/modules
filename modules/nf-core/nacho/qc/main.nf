// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NACHO_QC {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        rcc_files: List<Path>,
        sample_sheet: Path
    )

    stage:
    stageAs rcc_files, 'input/*'
    stageAs file("${moduleDir}/scripts/nacho_qc.R", checkIfExists: true), 'nacho_qc.R'

    output:
    record(
        id: id,
        nacho_qc_reports: files("*.html"),
        nacho_qc_png: files("*_mqc.png"),
        nacho_qc_txt: files("*_mqc.txt"),
    )

    script:
    """
    ./nacho_qc.R '${sample_sheet.name}'
    """

    stub:
    """
    touch qc.html
    touch qc_with_outliers.html
    touch AVG_vs_BD_mqc.png
    touch AVG_vs_MED_mqc.png
    touch BD_mqc.png
    touch FOV_mqc.png
    touch HKF_mqc.png
    touch HK_mqc.png
    touch LOD_mqc.png
    touch Neg_mqc.png
    touch PCA1_vs_PCA2_mqc.png
    touch PCAi_mqc.png
    touch PCA_mqc.png
    touch plot_normf_mqc.png
    touch Posctrl_linearity_mqc.png
    touch POSF_vs_NEGF_mqc.png
    touch Pos_mqc.png
    touch Pos_vs_neg_mqc.png
    touch normalized_qc_mqc.txt
    touch hk_detected_mqc.txt
    """
}
