// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GT_GFF3 {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff3: Path,
        gt_gff3_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gt_gff3: file("*.gt.gff3", optional: true),
        error_log: file("*.error.log", optional: true),
    )

    script:
    def args = gt_gff3_args ?: ''
    def prefix = output_prefix ?: id
    """
    gt \\
        gff3 \\
        ${args} \\
        ${gff3} \\
        > "${prefix}.gt.gff3" \\
        2>| >(tee "${prefix}.error.log" >&2) \\
        || echo "Errors from gt-gff3 printed to ${prefix}.error.log"

    if grep -q "gt gff3: error:" "${prefix}.error.log"; then
        echo "gt-gff3 failed to parse ${gff3}"

        rm ${prefix}.gt.gff3
    else
        echo "gt-gff3 successfully parsed ${gff3}"

        mv \\
            ${prefix}.error.log \\
            gt_gff3.stderr
    fi
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.gt.gff3
    touch ${prefix}.error.log
    touch gt_gff3.stderr
    """
}
