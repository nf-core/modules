// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLASTID_PSITE {
    tag id
    label "process_single"

    // WARN: Version information not provided by tool on CLI. Please update version string below when bumping container versions.
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bam_index: Path,
        rois_txt: Path,
        plastid_psite_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        metagene_profiles: file("*_metagene_profiles.txt"),
        p_offsets_png: file("*_p_offsets.png"),
        p_offsets: file("*_p_offsets.txt"),
    )

    script:
    def prefix = output_prefix ?: id
    def args = plastid_psite_args ?: ""
    """
    psite \
        "${rois_txt}" \\
        "${prefix}" \\
        --count_files "${bam}" \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_metagene_profiles.txt
    touch ${prefix}_p_offsets.png
    touch ${prefix}_p_offsets.txt
    """
}
