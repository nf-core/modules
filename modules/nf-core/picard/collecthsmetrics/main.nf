// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_COLLECTHSMETRICS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        bait_intervals: Path,
        target_intervals: Path,
        ref: Path?,
        ref_fai: Path?,
        ref_dict: Path?,
        ref_gzi: Path?,
        picard_collecthsmetrics_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bait_intervals, 'baits/*'
    stageAs target_intervals, 'targets/*'

    output:
    record(
        id: id,
        metrics: file("*_metrics"),
    )

    script:
    def args = picard_collecthsmetrics_args ?: ''
    def prefix = output_prefix ?: id
    def reference = ref != null ? "--REFERENCE_SEQUENCE ${ref}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard CollectHsMetrics] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }

    def bait_interval_list = "${bait_intervals}"
    def bait_intervallist_cmd = ""
    if (bait_interval_list =~ /.(bed|bed.gz)$/) {
        bait_interval_list = bait_interval_list.replaceAll(/.(bed|bed.gz)$/, ".interval_list")
        bait_intervallist_cmd = "picard -Xmx${avail_mem}M BedToIntervalList --INPUT ${bait_intervals} --OUTPUT ${bait_interval_list} --SEQUENCE_DICTIONARY ${ref_dict} --TMP_DIR ."
    }

    def target_interval_list = "${target_intervals}"
    def target_intervallist_cmd = ""
    if (target_interval_list =~ /.(bed|bed.gz)$/) {
        target_interval_list = target_interval_list.replaceAll(/.(bed|bed.gz)$/, ".interval_list")
        target_intervallist_cmd = "picard -Xmx${avail_mem}M BedToIntervalList --INPUT ${target_intervals} --OUTPUT ${target_interval_list} --SEQUENCE_DICTIONARY ${ref_dict} --TMP_DIR ."
    }
    """
    ${bait_intervallist_cmd}
    ${target_intervallist_cmd}

    picard \\
        -Xmx${avail_mem}M \\
        CollectHsMetrics \\
        ${args} \\
        ${reference} \\
        --BAIT_INTERVALS ${bait_interval_list} \\
        --TARGET_INTERVALS ${target_interval_list} \\
        --INPUT ${bam} \\
        --OUTPUT ${prefix}.CollectHsMetrics.coverage_metrics
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.CollectHsMetrics.coverage_metrics
    """
}
