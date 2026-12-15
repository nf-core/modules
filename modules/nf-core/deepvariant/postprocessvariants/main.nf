// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPVARIANT_POSTPROCESSVARIANTS {
    tag id
    label 'process_medium'

    //Conda is not supported at the moment
    container "docker.io/google/deepvariant:1.10.0"

    input:
    record(
        id: String,
        variant_calls_tfrecord_files: List<Path>,
        gvcf_tfrecords: List<Path>,
        small_model_calls: List<Path>?,
        phase_inputs: List<Path>?,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        gzi: Path?,
        deepvariant_postprocessvariants_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf.gz"),
        vcf_index: file("${prefix}.vcf.gz.{tbi,csi}"),
        gvcf: file("${prefix}.g.vcf.gz"),
        gvcf_index: file("${prefix}.g.vcf.gz.{tbi,csi}"),
        phased_reads_switches: file("${prefix}.phased_reads_switches.tsv", optional: true),
        phased_reads_corrected: file("${prefix}.phased_reads_corrected.tsv", optional: true),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DEEPVARIANT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = deepvariant_postprocessvariants_args ?: ''
    prefix = output_prefix ?: id

    def regions = intervals != null ? "--regions ${intervals}" : ""
    def variant_calls_tfrecord_name = variant_calls_tfrecord_files[0].name.replaceFirst(/-\d{5}-of-\d{5}/, "")

    def gvcf_pattern = /^(.+)-\d{5}-of-(\d{5})$/
    if (!(gvcf_tfrecords[0].baseName ==~ gvcf_pattern)) {
        error("tfrecord baseName '" + gvcf_tfrecords[0].baseName + "' doesn't match the expected pattern")
    }
    def gvcf_tfrecord_name = gvcf_tfrecords[0].baseName.replaceFirst(/^(.+)-\d{5}-of-(\d{5})$/, '$1')
    def gvcf_shardCount = gvcf_tfrecords[0].baseName.replaceFirst(/^(.+)-\d{5}-of-(\d{5})$/, '$2')
    // Reconstruct the logical name - ${tfrecord_name}.examples.tfrecord@${task.cpus}.gz
    def gvcf_tfrecords_logical_name = "${gvcf_tfrecord_name}@${gvcf_shardCount}.gz"

    // The following block determines whether the small model was used, and if so, adds the variant calls from it
    // to the argument --small_model_cvo_records.
    def small_model_arg = ""
    if (small_model_calls != null && !small_model_calls.isEmpty()) {
        if (!(small_model_calls[0].baseName ==~ /^(.+)-\d{5}-of-(\d{5})$/)) {
            error("tfrecord baseName '" + small_model_calls[0].baseName + "' doesn't match the expected pattern")
        }
        def small_model_tfrecord_name = small_model_calls[0].baseName.replaceFirst(/^(.+)-\d{5}-of-(\d{5})$/, '$1')
        def small_model_shardCount = small_model_calls[0].baseName.replaceFirst(/^(.+)-\d{5}-of-(\d{5})$/, '$2')
        // Reconstruct the logical name. Example: test_call_variant_outputs.examples.tfrecord@12.gz
        def small_model_tfrecords_logical_name = "${small_model_tfrecord_name}@${small_model_shardCount}.gz"
        small_model_arg = "--small_model_cvo_records ${small_model_tfrecords_logical_name}"
    }

    // The following block determines whether phase info was outputted, and if so, adds the info from it
    // to the argument --phased_reads_input_path.
    def phased_inputs_arg = ""
    if (phase_inputs != null && !phase_inputs.isEmpty()) {
        if (!(phase_inputs[0].baseName ==~ /^(.+)-\d{5}-of-(\d{5})$/)) {
            error("read-phasing_debug baseName '" + phase_inputs[0].baseName + "' doesn't match the expected pattern")
        }
        def phase_input_name = phase_inputs[0].baseName.replaceFirst(/^(.+)-\d{5}-of-(\d{5})$/, '$1')
        def phase_input_shardCount = phase_inputs[0].baseName.replaceFirst(/^(.+)-\d{5}-of-(\d{5})$/, '$2')
        // Reconstruct the logical name. Example: test-read-phasing_debug@12.tsv
        def phase_input_logical_name = "${phase_input_name}@${phase_input_shardCount}.tsv"
        phased_inputs_arg = "--phased_reads_input_path ${phase_input_logical_name} " + "--phased_reads_switches_output_path ${prefix}.phased_reads_switches.tsv " + "--phased_reads_corrected_output_path ${prefix}.phased_reads_corrected.tsv"
    }

    """
    export MPLCONFIGDIR=\$PWD/.matplotlib
    mkdir -p \$MPLCONFIGDIR

    /opt/deepvariant/bin/postprocess_variants \\
        ${args} \\
        --ref "${fasta}" \\
        --infile "${variant_calls_tfrecord_name}" \\
        --outfile "${prefix}.vcf.gz" \\
        --nonvariant_site_tfrecord_path "${gvcf_tfrecords_logical_name}" \\
        --gvcf_outfile "${prefix}.g.vcf.gz" \\
        ${regions} \\
        ${small_model_arg} \\
        ${phased_inputs_arg} \\
        --cpus ${task.cpus}

    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DEEPVARIANT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    prefix = output_prefix ?: id
    def touch_phased = phase_inputs != null && !phase_inputs.isEmpty() ? "touch ${prefix}.phased_reads_switches.tsv ${prefix}.phased_reads_corrected.tsv" : ""
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    echo "" | gzip > ${prefix}.g.vcf.gz
    touch ${prefix}.g.vcf.gz.tbi
    ${touch_phased}

    """
}
