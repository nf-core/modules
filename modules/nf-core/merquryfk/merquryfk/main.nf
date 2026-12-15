// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MERQURYFK_MERQURYFK {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastk_hist: Path,
        fastk_ktab: List<Path>,
        assembly: Path,
        haplotigs: List<Path>,
        mathaptab: List<Path>?,
        pathaptab: List<Path>?,
        merquryfk_merquryfk_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        stats: file("${prefix}.completeness.stats"),
        bed: files("${prefix}.*_only.bed"),
        assembly_qv: files("${prefix}.*.qv"),
        qv: file("${prefix}.qv"),
        phased_block_bed: file("${prefix}.phased_block.bed", optional: true),
        phased_block_stats: file("${prefix}.phased_block.stats", optional: true),
        images: files("*.{pdf,png}", optional: true),
    )

    script:
    if ([mathaptab, pathaptab].any { tab -> tab } && ![mathaptab, pathaptab].every { tab -> tab }) {
        log.error("Error: Only one of the maternal and paternal hap tabs have been provided!")
    }

    def args = merquryfk_merquryfk_args ?: ''
    prefix = output_prefix ?: id
    def fk_ktab = fastk_ktab ? "${fastk_ktab.find { path -> path.name.endsWith(".ktab") }}" : ''
    def mat_hapktab = mathaptab ? "${mathaptab.find { path -> path.name.endsWith(".ktab") }}" : ''
    def pat_hapktab = pathaptab ? "${pathaptab.find { path -> path.name.endsWith(".ktab") }}" : ''

    // Concatenate multiple haps if provided into a "pseudo" second haplotype for polyploid genome assessment
    def concatenate_haps = haplotigs.size() > 1
    if (concatenate_haps && haplotigs.collect { hap -> hap.extension }.toUnique().size() > 1) {
        error("Error: Multiple haplotigs with different extensions found!")
    }
    def concat_out = haplotigs ? "concat_haps.${haplotigs[0].extension == 'gz' ? haplotigs[0].name.replaceFirst(/^(.*\.)?([^.]*\.[^.]*)$/, '$2') : haplotigs[0].extension}" : ""
    def concat_command = concatenate_haps ? "cat ${haplotigs.join(' ')} > ${concat_out}" : ""
    def cleanup_command = concatenate_haps ? "rm ${concat_out}" : ""
    def hap_input = haplotigs && concatenate_haps ? concat_out : haplotigs.join(' ')
    """
    ${concat_command}

    MerquryFK \\
        ${args} \\
        -T${task.cpus} \\
        ${fk_ktab} \\
        ${mat_hapktab} \\
        ${pat_hapktab} \\
        ${assembly} \\
        ${hap_input} \\
        ${prefix}

    ${cleanup_command}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.completeness.stats
    touch ${prefix}.qv
    touch ${prefix}._.qv
    touch ${prefix}._only.bed
    """
}
