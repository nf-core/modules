// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NGSCHECKMATE_VAFNCM {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vafs: List<Path>,
        ngscheckmate_vafncm_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pdf: file("*.pdf", optional: true),
        corr_matrix: file("*_corr_matrix.txt"),
        all: file("*_all.txt"),
        matched: file("*_matched.txt"),
    )

    script:
    def args = ngscheckmate_vafncm_args ?: ''
    def prefix = output_prefix ?: id
    """
    # tool has a bug where it misses the final file, so add a dummy one.
    cp ${vafs[0]} zzzzzz.vaf
    vaf_ncm.py -I . -O . -N ${prefix} ${args}

    # remove the existence of the dummy file
    rm zzzzzz.vaf
    sed -i.bak "/zzzzzz/d" ${prefix}_all.txt

    # generate a file with all the samples that do match, for consistency with the bam mode (ngscheckmate/ncm)
    sed "/unmatched/d" ${prefix}_all.txt > ${prefix}_matched.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_corr_matrix.txt
    touch ${prefix}_matched.txt
    touch ${prefix}_all.txt
    touch ${prefix}.pdf
    """
}
