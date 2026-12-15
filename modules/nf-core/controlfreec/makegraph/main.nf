// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CONTROLFREEC_MAKEGRAPH {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        ratio: Path,
        baf: Path?,
        ploidy: Integer,
        controlfreec_makegraph_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        png_baf: file("*_BAF.png"),
        png_ratio_log2: file("*_ratio.log2.png"),
        png_ratio: file("*_ratio.png"),
    )

    script:
    def args = controlfreec_makegraph_args ?: ""
    def prefix = output_prefix ?: id
    def baf_cmd = baf?.name ?: ""
    """
    cat \$(which makeGraph.R) | R --slave --args ${ploidy} ${args} ${ratio} ${baf_cmd}

    mv *_BAF.txt.png ${prefix}_BAF.png
    mv *_ratio.txt.log2.png ${prefix}_ratio.log2.png
    mv *_ratio.txt.png ${prefix}_ratio.png
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_BAF.png
    touch ${prefix}_ratio.log2.png
    touch ${prefix}_ratio.png
    """
}
