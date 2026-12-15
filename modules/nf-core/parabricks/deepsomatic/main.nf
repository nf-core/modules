// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARABRICKS_DEEPSOMATIC {
    tag id
    label 'process_high'
    label 'process_gpu'

    container "nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1"

    input:
    record(
        id: String,
        input_tumor: Path,
        index_tumor: Path,
        input_normal: Path,
        index_normal: Path,
        intervals: List<Path>?,
        fasta: Path,
        parabricks_deepsomatic_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz", optional: true),
        gvcf: file("*.g.vcf.gz", optional: true),
        index: file("*.vcf.gz.tbi", optional: true),
        compatible_versions: file("compatible_versions.yml", optional: true),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> ['conda', 'mamba'].contains(p) }.size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = parabricks_deepsomatic_args ?: ''
    def prefix = output_prefix ?: id
    def output_file = "${prefix}.vcf.gz"
    def interval_command = intervals ? intervals.collect { interval -> "--interval-file ${interval}" }.join(' ') : ""
    def num_gpus = task.accelerator ? "--num-gpus ${task.accelerator.request}" : ''
    """
    pbrun \\
        deepsomatic \\
        --ref ${fasta} \\
        --in-tumor-bam ${input_tumor} \\
        --in-normal-bam ${input_normal} \\
        --out-variants ${output_file} \\
        ${interval_command} \\
        ${num_gpus} \\
        --preserve-file-symlinks \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def output_cmd = "echo '' | gzip > ${prefix}.vcf.gz"
    """
    ${output_cmd}

    # Capture the full version output once and store it in a variable
    pbrun_version_output=\$(pbrun deepsomatic --version 2>&1)

    # Generate compatible_versions.yml
    cat <<EOF > compatible_versions.yml
    "${task.process}":
        pbrun_version: \$(echo "\$pbrun_version_output" | grep "pbrun:" | awk '{print \$2}')
        compatible_with:
        \$(echo "\$pbrun_version_output" | awk '/Compatible With:/,/^---/{ if (\$1 ~ /^[A-Z]/ && \$1 != "Compatible" && \$1 != "---") { printf "  %s: %s\\n", \$1, \$2 } }')
    EOF
    """
}
