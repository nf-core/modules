// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CONTROLFREEC_FREEC2CIRCOS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        ratio: Path,
        controlfreec_freec2circos_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        circos: file("*.circos.txt"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    freec2circos.pl -f ${ratio} ${controlfreec_freec2circos_args ?: ''} > ${prefix}.circos.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.circos.txt
    """
}
