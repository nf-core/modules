// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_COLLECTREADCOUNTS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        intervals: Path,
        fasta: Path?,
        fai: Path?,
        dict: Path?,
        gatk4_collectreadcounts_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        hdf5: file("*.hdf5", optional: true),
        tsv: file("*.tsv", optional: true),
    )

    script:
    def args = gatk4_collectreadcounts_args ?: ''
    def prefix = output_prefix ?: id

    def reference = fasta ? "--reference ${fasta}" : ""
    def extension = args.contains("--format HDF5")
        ? "hdf5"
        : args.contains("--format TSV")
            ? "tsv"
            : "hdf5"

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK COLLECTREADCOUNTS] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        CollectReadCounts \\
        --input ${input} \\
        --intervals ${intervals} \\
        --output ${prefix}.${extension} \\
        ${reference} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def args = gatk4_collectreadcounts_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("--format HDF5")
        ? "hdf5"
        : args.contains("--format TSV")
            ? "tsv"
            : "hdf5"
    """
    touch ${prefix}.${extension}
    """
}
