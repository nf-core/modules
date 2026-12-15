// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GTDBTK_GTDBTONCBIMAJORITYVOTE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtdbtk_outdir: Path,
        ar53_metadata: Path?,
        bac120_metadata: Path?,
        gtdbtk_prefix: String?,
        gtdbtk_gtdbtoncbimajorityvote_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.ncbi.tsv"),
    )

    script:
    if (!bac120_metadata && !ar53_metadata) {
        log.error("ERROR: Neither the ar53 or bac120 metadata files were provided to GTDBTK_GTDBTONCBIMAJORITYVOTE!")
    }
    def prefix = output_prefix ?: id
    def args = gtdbtk_gtdbtoncbimajorityvote_args ?: ""
    def prefix_arg = gtdbtk_prefix ? "--gtdbtk_prefix ${gtdbtk_prefix}" : ""
    bac120 = bac120_metadata ? "--bac120_metadata_file ${bac120_metadata}" : ""
    ar53 = ar53_metadata ? "--ar53_metadata_file ${ar53_metadata}" : ""
    """
    gtdb_to_ncbi_majority_vote.py \\
        --gtdbtk_output_dir ${gtdbtk_outdir} \\
        ${prefix_arg} \\
        ${bac120} \\
        ${ar53} \\
        --output_file ${prefix}.ncbi.tsv \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch gtdbtk.${prefix}.ncbi.tsv
    """
}
