// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STARFUSION_DETECT {
    tag id
    label 'process_high'
    // WARN: Tool is reporting wrong version number in current release, please check if this is fixed when updating.
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>?,
        junction: Path?,
        reference: Path,
        starfusion_detect_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fusions: file("*.fusion_predictions.tsv"),
        abridged: file("*.abridged.tsv"),
        coding_effect: file("*.coding_effect.tsv", optional: true),
    )

    script:
    def prefix = output_prefix ?: "${id}.starfusion"
    def fastq_arg = reads ? (single_end ? "--left_fq ${reads[0]}" : "--left_fq ${reads[0]} --right_fq ${reads[1]}") : ""
    def junction_arg = junction ? "-J ${junction}" : ""
    def args = starfusion_detect_args ?: ''
    """
    STAR-Fusion \\
        --genome_lib_dir ${reference} \\
        ${fastq_arg} \\
        ${junction_arg} \\
        --CPU ${task.cpus} \\
        --output_dir . \\
        ${args}

    mv star-fusion.fusion_predictions.tsv ${prefix}.fusion_predictions.tsv
    mv star-fusion.fusion_predictions.abridged.tsv ${prefix}.abridged.tsv
    if [ -f star-fusion.fusion_predictions.abridged.coding_effect.tsv ]; then
        mv star-fusion.fusion_predictions.abridged.coding_effect.tsv ${prefix}.abridged.coding_effect.tsv
    fi
    """

    stub:
    def prefix = output_prefix ?: "${id}.starfusion"
    """
    touch ${prefix}.fusion_predictions.tsv
    touch ${prefix}.abridged.tsv
    touch ${prefix}.abridged.coding_effect.tsv
    """
}
