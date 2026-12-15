// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LAST_DOTPLOT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        maf: Path,
        annot_b: Path?,
        annot_a: Path?,
        format: String,
        filter: String?,
        last_dotplot_args: String?,
        maf_linked_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        plot: file("*.{gif,png}"),
    )

    script:
    def args = last_dotplot_args ?: ''
    def args2 = maf_linked_args ?: ''
    def prefix = output_prefix ?: id
    def annot_a_arg = annot_a ? "-a ${annot_a}" : ''
    def annot_b_arg = annot_b ? "-b ${annot_b}" : ''
    def input_command = filter ? "maf-linked ${args2}" : "zcat -f"
    """
    TTF=/home/runner/conda_pkgs_dir/open-fonts-0.7.0-1/fonts/open-fonts/DejaVuSansMono-Regular.ttf
    [ -e "\$TTF" ] || TTF="/opt/conda/fonts/open-fonts/DejaVuSansMono-Regular.ttf"
    ${input_command} ${maf} |
    last-dotplot \\
        -f \$TTF \\
        ${args} \\
        ${annot_a_arg} \\
        ${annot_b_arg} \\
        - \\
        ${prefix}.${format}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.${format}
    """
}
