// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CLEANIFIER_FILTER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        index: Path,
        info: Path,
        cleanifier_filter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files("*.clean*keep.fastq.gz"),
        removed: files("*.clean*filter.fastq.gz", optional: true),
    )

    script:
    def args = cleanifier_filter_args ?: ''
    def prefix = output_prefix ?: id
    def input_reads = single_end ? "--fastq ${reads.join(' ')}" : "--fastq ${reads[0]} --pairs ${reads[1]}"
    def index_base = index.baseName
    def quarter_cpus = task.cpus.intdiv(4)
    def threads_compression = quarter_cpus > 1 ? quarter_cpus : 1
    def threads = task.cpus - threads_compression > 1 ? task.cpus - threads_compression : 1
    """
    cleanifier filter \\
        ${input_reads} \\
        --index ${index_base} \\
        --out ${prefix}.clean \\
        --threads ${threads} \\
        --compression gz \\
        --compression-threads ${threads_compression} \\
        ${args}
    """

    stub:
    def args = cleanifier_filter_args ?: ''
    def prefix = output_prefix ?: id
    def keep_host = args.contains("--keep-host")
    if (single_end) {
        """
        echo "" | gzip > ${prefix}.clean_keep.fastq.gz
        ${keep_host ? "echo \"\" | gzip > ${prefix}.clean_filter.fastq.gz" : ""}
        """
    }
    else {
        """
        echo ""| gzip > ${prefix}.clean_1_keep.fastq.gz
        echo "" | gzip > ${prefix}.clean_2_keep.fastq.gz
        ${keep_host ? "echo \"\" | gzip > ${prefix}.clean_1_filter.fastq.gz" : ""}
        ${keep_host ? "echo \"\" | gzip > ${prefix}.clean_2_filter.fastq.gz" : ""}
        """
    }
}
