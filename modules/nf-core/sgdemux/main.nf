// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SGDEMUX {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    // Input fastq's must be bgzipped for compatibility with sgdemux
    record(
        id: String,
        sample_sheet: Path,
        fastqs_dir: Path,
        sgdemux_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sample_fastq: files("${prefix}/*_R*.fastq.gz"),
        metrics: file("${prefix}/metrics.tsv"),
        most_frequent_unmatched: file("${prefix}/most_frequent_unmatched.tsv"),
        per_project_metrics: file("${prefix}/per_project_metrics.tsv"),
        per_sample_metrics: file("${prefix}/per_sample_metrics.tsv"),
        sample_barcode_hop_metrics: file("${prefix}/sample_barcode_hop_metrics.tsv"),
    )

    script:
    def args = sgdemux_args ?: ''
    prefix = output_prefix ?: id
    """
    sgdemux \\
        --sample-metadata ${sample_sheet} \\
        --fastqs ${fastqs_dir} \\
        --output-dir ${prefix} \\
        --demux-threads ${task.cpus} \\
        --compressor-threads ${task.cpus} \\
        --writer-threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}

    for sample in \$(cut -d, -f2 ${sample_sheet} | tail -n +2 ); do
        uppercase_sample=\$(echo \$sample | tr '[:lower:]' '[:upper:]')
        echo | gzip > ${prefix}/\${sample}_\${uppercase_sample}_L001_R1_001.fastq.gz
        echo | gzip > ${prefix}/\${sample}_\${uppercase_sample}_L001_R2_001.fastq.gz
    done

    echo | gzip > ${prefix}/out_L001_R1_001.fastq.gz
    echo | gzip > ${prefix}/out_L001_R2_001.fastq.gz

    touch ${prefix}/metrics.tsv
    touch ${prefix}/most_frequent_unmatched.tsv
    touch ${prefix}/per_project_metrics.tsv
    touch ${prefix}/per_sample_metrics.tsv
    touch ${prefix}/sample_barcode_hop_metrics.tsv
    """
}
