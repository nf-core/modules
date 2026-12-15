// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLASTID_MAKEWIGGLE {
    tag id
    label "process_single"

    // WARN: Version information not provided by tool on CLI. Please update version string below when bumping container versions.
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bam_index: Path,
        p_offsets: Path?,
        mapping_rule: String,
        plastid_makewiggle_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tracks: files("*.{wig,bedgraph}"),
    )

    script:
    if (mapping_rule == 'fiveprime_variable' && !p_offsets) {
        error("p_offsets file is required when using mapping_rule 'fiveprime_variable'")
    }
    def prefix = output_prefix ?: id
    def args = plastid_makewiggle_args ?: ""
    def offset_arg = mapping_rule == 'fiveprime_variable' ? "--offset ${p_offsets}" : ""
    def extension = args.contains('--output_format bedgraph') ? "bedgraph" : "wig"
    """
    make_wiggle \\
        --count_files "${bam}" \\
        ${offset_arg} \\
        --${mapping_rule} \\
        -o "${prefix}" \\
        ${args}

    if [ "${extension}" = "bedgraph" ]; then
        for FILE in *.wig; do
            mv "\$FILE" "\${FILE%.wig}.bedgraph"
        done
    fi
    """

    stub:
    if (mapping_rule == 'fiveprime_variable' && !p_offsets) {
        error("p_offsets file is required when using mapping_rule 'fiveprime_variable'")
    }
    def prefix = output_prefix ?: id
    def args = plastid_makewiggle_args ?: ""
    def extension = args.contains('--output_format bedgraph') ? "bedgraph" : "wig"
    """
    touch ${prefix}_fw.${extension}
    touch ${prefix}_rc.${extension}
    """
}
