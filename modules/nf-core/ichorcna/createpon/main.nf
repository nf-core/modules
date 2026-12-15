// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ICHORCNA_CREATEPON {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        wigs: List<Path>,
        gc_wig: Path,
        map_wig: Path?,
        centromere: Path?,
        rep_time_wig: Path?,
        exons: Path?,
        ichorcna_createpon_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/ichorcna_createpon.R", checkIfExists: true), 'ichorcna_createpon.R'

    output:
    record(
        id: id,
        rds: file("${prefix}*.rds"),
        txt: file("${prefix}*.txt")
    )

    script:
    // args are R code passed as one single-quoted shell argument; escape quotes such as scStates='c(1,3)'
    def args = (ichorcna_createpon_args ?: '').replace("'", "'\\''")
    prefix   = output_prefix ?: "PoN"
    """
    ./ichorcna_createpon.R '${wigs.join(' ')}' '${prefix}' '${gc_wig}' '${map_wig?.name ?: ''}' '${centromere?.name ?: ''}' '${rep_time_wig?.name ?: ''}' '${exons?.name ?: ''}' '${args}'
    """

    stub:
    prefix = output_prefix ?: "PoN"
    """
    touch ${prefix}.rds
    touch ${prefix}.txt
    """
}
