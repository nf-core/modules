// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MOSDEPTH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        bed: Path?,
        fasta: Path?,
        quantize_labels: List<String>?,
        mosdepth_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        global_txt: file('*.global.dist.txt'),
        summary_txt: file('*.summary.txt'),
        regions_txt: file('*.region.dist.txt', optional: true),
        per_base_d4: file('*.per-base.d4', optional: true),
        per_base_bed: file('*.per-base.bed.gz', optional: true),
        per_base_csi: file('*.per-base.bed.gz.csi', optional: true),
        regions_bed: file('*.regions.bed.gz', optional: true),
        regions_csi: file('*.regions.bed.gz.csi', optional: true),
        quantized_bed: file('*.quantized.bed.gz', optional: true),
        quantized_csi: file('*.quantized.bed.gz.csi', optional: true),
        thresholds_bed: file('*.thresholds.bed.gz', optional: true),
        thresholds_csi: file('*.thresholds.bed.gz.csi', optional: true),
    )

    script:
    def args = mosdepth_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--fasta ${fasta}" : ""
    def interval = bed ? "--by ${bed}" : ""
    def quantize_env_vars = []
    if (quantize_labels && quantize_labels.size() > 0) {
        quantize_env_vars = (0..<quantize_labels
            .size())
            .collect { index ->
                "MOSDEPTH_Q${index}=${quantize_labels[index]}"
            }
            .toList()
    }
    if (bed && (args.contains("--by") || args.contains("-b "))) {
        error("'--by' can only be specified once when running mosdepth! Either remove input BED file definition or remove '--by' from 'ext.args' definition")
    }
    if (args.contains("--thresholds") && !(bed || args.contains("--by") || args.contains("-b "))) {
        error("'--thresholds' can only be specified in conjunction with '--by' or an input bed file")
    }

    """
    ${quantize_env_vars.join(" ")} mosdepth \\
        --threads ${task.cpus} \\
        ${interval} \\
        ${reference} \\
        ${args} \\
        ${prefix} \\
        ${bam}
    """

    stub:
    def args = mosdepth_args ?: ''
    def prefix = output_prefix ?: id
    if (bed && (args.contains("--by") || args.contains("-b "))) {
        error("'--by' can only be specified once when running mosdepth! Either remove input BED file definition or remove '--by' from 'ext.args' definition")
    }
    if (args.contains("--thresholds") && !(bed || args.contains("--by") || args.contains("-b "))) {
        error("'--thresholds' can only be specified in conjunction with '--by' or an input bed file")
    }
    """
    touch ${prefix}.global.dist.txt
    touch ${prefix}.region.dist.txt
    touch ${prefix}.summary.txt
    touch ${prefix}.per-base.d4
    echo "" | gzip > ${prefix}.per-base.bed.gz
    touch ${prefix}.per-base.bed.gz.csi
    echo "" | gzip > ${prefix}.regions.bed.gz
    touch ${prefix}.regions.bed.gz.csi
    echo "" | gzip > ${prefix}.quantized.bed.gz
    touch ${prefix}.quantized.bed.gz.csi
    echo "" | gzip > ${prefix}.thresholds.bed.gz
    touch ${prefix}.thresholds.bed.gz.csi
    """
}
