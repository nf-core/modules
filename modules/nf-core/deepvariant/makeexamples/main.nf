// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPVARIANT_MAKEEXAMPLES {
    tag id
    label 'process_high'

    //Conda is not supported at the moment
    container "docker.io/google/deepvariant:1.10.0"

    input:
    record(
        id: String,
        input: Path,
        index: Path,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        gzi: Path?,
        par_bed: Path?,
        with_phasing: Boolean,
        deepvariant_makeexamples_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        examples: files("${prefix}.examples.tfrecord-*-of-*.gz*"),
        gvcf: files("${prefix}.gvcf.tfrecord-*-of-*.gz"),
        small_model_calls: files("${small_model_filename}", optional: true),
        read_phase_inputs: files("${prefix}-read-phasing_debug-*of-*.tsv", optional: true),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DEEPVARIANT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = deepvariant_makeexamples_args ?: ''
    prefix = output_prefix ?: id
    def prefix_head = prefix.replaceFirst(/\..*$/, '')
    def prefix_tail = prefix.replaceFirst(/^[^.]*\./, '')
    small_model_filename = (prefix.contains('.')
        ? "${prefix_head}_call_variant_outputs.${prefix_tail}.examples.tfrecord-*-of-*.gz"
        : "${prefix}_call_variant_outputs.examples.tfrecord-*-of-*.gz")
    def regions = intervals != null ? "--regions ${intervals}" : ""
    def par_regions = par_bed != null ? "--par_regions_bed=${par_bed}" : ""

    def phasing_args = (with_phasing
        ? "--phase_reads --track_ref_reads --output_phase_info --output_local_read_phasing ./${prefix}-read-phasing_debug@${task.cpus}.tsv"
        : '')

    """
    export MPLCONFIGDIR=\$PWD/.matplotlib
    mkdir -p \$MPLCONFIGDIR

    seq 0 ${task.cpus - 1} | parallel -q --halt 2 --line-buffer /opt/deepvariant/bin/make_examples \\
        --mode calling \\
        --ref "${fasta}" \\
        --reads "${input}" \\
        --examples "./${prefix}.examples.tfrecord@${task.cpus}.gz" \\
        --gvcf "./${prefix}.gvcf.tfrecord@${task.cpus}.gz" \\
        ${regions} \\
        ${par_regions} \\
        ${args} \\
        ${phasing_args} \\
        --task {}
    """

    stub:
    prefix = output_prefix ?: id
    def prefix_head = prefix.replaceFirst(/\..*$/, '')
    def prefix_tail = prefix.replaceFirst(/^[^.]*\./, '')
    small_model_filename = (prefix.contains('.')
        ? "${prefix_head}_call_variant_outputs.${prefix_tail}.examples.tfrecord-*-of-*.gz"
        : "${prefix}_call_variant_outputs.examples.tfrecord-*-of-*.gz")
    """
    printf -v SHARD_COUNT "%04d" ${task.cpus}
    for i in \$( seq -f "%04g" 0 ${task.cpus - 1} )
    do
        echo "" | gzip > ${prefix}.examples.tfrecord-\$i-of-\$SHARD_COUNT.tfrecord.gz
        touch ${prefix}.examples.tfrecord-\$i-of-\$SHARD_COUNT.tfrecord.gz.example_info.json
        echo "" | gzip > ${prefix}.gvcf.tfrecord-\$i-of-\$SHARD_COUNT.tfrecord.gz
        touch ${prefix}-read-phasing_debug-\$i-of-\$SHARD_COUNT.tsv
    done
    """
}
