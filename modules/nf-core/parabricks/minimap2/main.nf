// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARABRICKS_MINIMAP2 {
    tag id
    label 'process_high'
    label 'process_gpu'

    container "nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1"

    input:
    record(
        id: String,
        reads: Path,
        fasta: Path,
        intervals: List<Path>?,
        known_sites: List<Path>?,
        output_fmt: String,
        parabricks_minimap2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam", optional: true),
        bai: file("*.bai", optional: true),
        cram: file("*.cram", optional: true),
        crai: file("*.crai", optional: true),
        bqsr_table: file("*.table", optional: true),
        qc_metrics: file("*_qc_metrics", optional: true),
        duplicate_metrics: file("*.duplicate-metrics.txt", optional: true),
        compatible_versions: file("compatible_versions.yml", optional: true),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> ['conda', 'mamba'].contains(p) }.size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = parabricks_minimap2_args ?: ''
    def prefix = output_prefix ?: id

    // Determine input format and set appropriate command flag
    def in_command = ""
    if (reads.name ==~ ".*\\.(fastq|fq)(\\.gz)?\$") {
        in_command = "--in-fq ${reads}"
    }
    else if (reads.name.endsWith('.bam')) {
        in_command = "--in-bam ${reads}"
    }
    else {
        error("Unsupported input file format: ${reads.name}. Supported formats: fastq, fastq.gz, fq, fq.gz, bam")
    }
    def extension = output_fmt

    def known_sites_command = known_sites ? known_sites.collect { knownSite -> "--knownSites ${knownSite}" }.join(' ') : ""
    def known_sites_output_cmd = known_sites ? "--out-recal-file ${prefix}.table" : ""
    def intervals_command = intervals ? intervals.collect { interval -> "--interval-file ${interval}" }.join(' ') : ""

    def num_gpus = task.accelerator ? "--num-gpus ${task.accelerator.request}" : ''
    """
    pbrun \\
        minimap2 \\
        --ref ${fasta} \\
        ${in_command} \\
        --out-bam ${prefix}.${extension} \\
        ${known_sites_command} \\
        ${known_sites_output_cmd} \\
        ${intervals_command} \\
        ${num_gpus} \\
        --preserve-file-symlinks \\
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> ['conda', 'mamba'].contains(p) }.size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = parabricks_minimap2_args ?: ''
    def prefix = output_prefix ?: id
    def extension = output_fmt
    def extension_index = output_fmt == "cram" ? "crai" : "bai"
    def known_sites_output = known_sites ? "touch ${prefix}.table" : ""
    def qc_metrics_output = args.contains("--out-qc-metrics-dir") ? "mkdir ${prefix}_qc_metrics" : ""
    def duplicate_metrics_output = args.contains("--out-duplicate-metrics") ? "touch ${prefix}.duplicate-metrics.txt" : ""
    """
    touch ${prefix}.${extension}
    touch ${prefix}.${extension}.${extension_index}
    ${known_sites_output}
    ${qc_metrics_output}
    ${duplicate_metrics_output}

    # Capture the full version output once and store it in a variable
    pbrun_version_output=\$(pbrun minimap2 --version 2>&1)

    # We handle this different to the other modules because minimap does not begin with an Uppercase letter

    # Generate compatible_versions.yml
    cat <<EOF > compatible_versions.yml
    "${task.process}":
        pbrun_version: \$(echo "\$pbrun_version_output" | grep "pbrun:" | awk '{print \$2}')
        compatible_with:
        \$(echo "\$pbrun_version_output" | tr '\\t' ' ' | awk -F':' '/Compatible With:/,/^---/ { if (\$0 !~ /Compatible With:/ && \$0 !~ /^---\$/ && index(\$0,":")>0) { key=\$1; val=\$2; gsub(/^[ ]+|[ ]+\$/, "", key); gsub(/^[ ]+|[ ]+\$/, "", val); printf "  %s: %s\\n", key, val } }')
    EOF
    """
}
