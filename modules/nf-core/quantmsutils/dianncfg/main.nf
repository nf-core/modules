// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process QUANTMSUTILS_DIANNCFG {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        enzyme: String,
        fixed_modifications: String,
        variable_modifications: String,
        quantmsutils_dianncfg_args: String?
    )

    output:
    record(
        id: id,
        diann_cfg: file("diann_config.cfg"),
        log: file("*.log"),
    )

    script:
    def args = quantmsutils_dianncfg_args ?: ''
    """
    quantmsutilsc dianncfg \\
        --enzyme "${enzyme}" \\
        --fix_mod "${fixed_modifications}" \\
        --var_mod "${variable_modifications}" \\
        ${args} 2>&1 | tee GENERATE_DIANN_CFG.log
    """

    stub:
    """
    echo "--cut K*,R*,!*P --fixed-mod Carbamidomethyl,57.021464,C --var-mod Oxidation,15.994915,M" > diann_config.cfg
    touch GENERATE_DIANN_CFG.log
    """
}
