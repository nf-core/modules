// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPVARIANT_CALLVARIANTS {
    tag id
    label 'process_high'

    //Conda is not supported at the moment
    container "docker.io/google/deepvariant:1.10.0"

    input:
    record(
        id: String,
        make_examples_tfrecords: List<Path>,
        deepvariant_callvariants_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        call_variants_tfrecords: file("${prefix}.call-*-of-*.tfrecord.gz"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DEEPVARIANT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = deepvariant_callvariants_args ?: ''
    prefix = output_prefix ?: id

    def examples_basename = make_examples_tfrecords[0].baseName
    if (!(examples_basename ==~ /^(.+)-\d{5}-of-(\d{5})$/)) {
        error("tfrecord baseName '" + examples_basename + "' doesn't match the expected pattern")
    }
    def examples_tfrecord_name = examples_basename.replaceFirst(/^(.+)-\d{5}-of-(\d{5})$/, '$1')
    def shardCount = examples_basename.replaceFirst(/^(.+)-\d{5}-of-(\d{5})$/, '$2')
    // Reconstruct the logical name - ${tfrecord_name}.examples.tfrecord@${task.cpus}.gz
    def examples_tfrecords_logical_name = "${examples_tfrecord_name}@${shardCount}.gz"

    """
    export MPLCONFIGDIR=\$PWD/.matplotlib
    mkdir -p \$MPLCONFIGDIR

    /opt/deepvariant/bin/call_variants \\
        ${args} \\
        --outfile "${prefix}.call.tfrecord.gz" \\
        --examples "${examples_tfrecords_logical_name}"

    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.call-00000-of-00001.tfrecord.gz

    """
}
