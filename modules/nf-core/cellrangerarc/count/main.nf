// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLRANGERARC_COUNT {
    tag id
    label 'process_high'

    container "quay.io/nf-core/cellranger-arc:2.0.2"

    input:
    record(
        id: String,
        reads: Set<Path>,
        reference: Path,
        sample_type: List<String>,
        sub_sample: List<String>,
        cellrangerarc_count_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs reads, "fastqs/*"

    output:
    record(
        id: id,
        outs: files("${prefix}/outs/**"),
        lib: file("${prefix}_lib.csv"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGERARC_COUNT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = cellrangerarc_count_args ?: ''
    def reference_name = reference.name
    def sample_types = sample_type.join(",")
    def sample_names = sub_sample.join(",")
    def lib_csv = id + "_lib.csv"

    prefix = output_prefix ?: id

    """
    fastq_folder=\$(readlink -f fastqs)

    python3 <<CODE

    sample_types = "${sample_types}".split(",")
    sample_names = "${sample_names}".split(",")
    unique_samples_names = set(sample_names)

    lib_csv = open("${lib_csv}", "w")
    lib_csv.write("fastqs,sample,library_type")

    for i in range(0, len(sample_types)):
        if sample_names[i] in unique_samples_names:
            unique_samples_names.remove(
                sample_names[i]
            )  # this has to be done to account for different Lane files (e.g., L002)
            if sample_types[i] == "gex":
                lib_csv.write("\\n{},{},{}".format("\${fastq_folder}", sample_names[i], "Gene Expression"))
            else:
                lib_csv.write("\\n{},{},{}".format("\${fastq_folder}", sample_names[i], "Chromatin Accessibility"))

    lib_csv.close()

    print("Wrote lib.csv file to {}".format("${lib_csv}"))

    CODE

    cellranger-arc \\
        count \\
        --id='${prefix}' \\
        --libraries=${lib_csv} \\
        --reference=${reference_name} \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga()} \\
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGERARC_COUNT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }

    prefix = output_prefix ?: id

    """
    mkdir -p "${prefix}/outs/"
    touch ${prefix}/outs/fake_file.txt
    touch ${prefix}_lib.csv
    """
}
