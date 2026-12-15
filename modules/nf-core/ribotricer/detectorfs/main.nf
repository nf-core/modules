// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RIBOTRICER_DETECTORFS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        candidate_orfs: Path,
        strandedness: String,
        ribotricer_detectorfs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        protocol: file('*_protocol.txt', optional: true),
        bam_summary: file('*_bam_summary.txt'),
        read_length_dist: file('*_read_length_dist.pdf'),
        metagene_profile_5p: file('*_metagene_profiles_5p.tsv'),
        metagene_profile_3p: file('*_metagene_profiles_3p.tsv'),
        metagene_plots: file('*_metagene_plots.pdf'),
        psite_offsets: file('*_psite_offsets.txt', optional: true),
        pos_wig: file('*_pos.wig'),
        neg_wig: file('*_neg.wig'),
        orfs: file('*_translating_ORFs.tsv'),
    )

    script:
    def args = ribotricer_detectorfs_args ?: ''
    def prefix = output_prefix ?: id
    def strandedness_cmd = ''

    if (strandedness == "forward") {
        strandedness_cmd = "--stranded yes"
    }
    else if (strandedness == "reverse") {
        strandedness_cmd = "--stranded reverse"
    }
    //
    // Specifying unstranded seems broken - see
    // https://github.com/smithlabcode/ribotricer/issues/153. Leaving it
    // undefined works, though ribotricer may incorrectly infer
    // strandednesss?
    //
    //case "unstranded":
    //    strandedness_cmd = "--stranded no"
    //    break
    """
    ribotricer detect-orfs \\
        --bam ${bam} \\
        --ribotricer_index ${candidate_orfs} \\
        --prefix ${prefix} \\
        ${strandedness_cmd} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_protocol.txt
    touch ${prefix}_bam_summary.txt
    touch ${prefix}_read_length_dist.pdf
    touch ${prefix}_metagene_profiles_5p.tsv
    touch ${prefix}_metagene_profiles_3p.tsv
    touch ${prefix}_metagene_plots.pdf
    touch ${prefix}_psite_offsets.txt
    touch ${prefix}_pos.wig
    touch ${prefix}_neg.wig
    touch ${prefix}_translating_ORFs.tsv
    """
}
