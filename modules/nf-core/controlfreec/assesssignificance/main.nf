// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CONTROLFREEC_ASSESSSIGNIFICANCE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cnvs: Path,
        ratio: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        p_value_txt: file("*.p.value.txt"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    cat \$(which assess_significance.R) | R --slave --args ${cnvs} ${ratio}

    mv *.p.value.txt ${prefix}.p.value.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.p.value.txt
    """
}
