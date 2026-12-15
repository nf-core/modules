// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARABRICKS_HAPLOTYPECALLER {
    tag id
    label 'process_high'
    label 'process_gpu'

    container "nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path?,
        intervals: List<Path>?,
        fasta: Path,
        out_ext: String,
        parabricks_haplotypecaller_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf", optional: true),
        vcf_gz: file("${prefix}.vcf.gz", optional: true),
        vcf_tbi: file("${prefix}.vcf.gz.tbi", optional: true),
        gvcf: file("${prefix}.g.vcf.gz", optional: true),
        gvcf_tbi: file("${prefix}.g.vcf.gz.tbi", optional: true),
        compatible_versions: file("compatible_versions.yml", optional: true),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> ['conda', 'mamba'].contains(p) }.size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = parabricks_haplotypecaller_args ?: ''
    prefix = output_prefix ?: id
    def gvcf = out_ext == 'g.vcf.gz' ? "--gvcf" : ''
    def intervals_command = intervals ? (intervals instanceof List ? intervals.collect { interval -> "--interval-file ${interval}" }.join(' ') : "--interval-file ${intervals}") : ""
    def num_gpus = task.accelerator ? "--num-gpus ${task.accelerator.request}" : ''
    if (out_ext !in ['vcf', 'vcf.gz', 'g.vcf.gz']) {
        error("parabricks/haplotypecaller: Invalid out_ext: ${out_ext}. Allowed values are: vcf, vcf.gz, g.vcf.gz")
    }
    if (args.tokenize().contains('--gvcf')) {
        error("parabricks/haplotypecaller: Do not pass --gvcf in ext.args, set out_ext to 'g.vcf.gz' instead")
    }
    """
    pbrun \\
        haplotypecaller \\
        --ref ${fasta} \\
        --in-bam ${input} \\
        --out-variants ${prefix}.${out_ext} \\
        ${gvcf} \\
        ${intervals_command} \\
        ${num_gpus} \\
        --preserve-file-symlinks \\
        ${args}
    """

    stub:
    def args = parabricks_haplotypecaller_args ?: ''
    prefix = output_prefix ?: id
    def output_cmd = out_ext.endsWith(".gz") ? "echo \"\" | gzip > ${prefix}.${out_ext}; touch ${prefix}.${out_ext}.tbi" : "touch ${prefix}.${out_ext}"
    if (out_ext !in ['vcf', 'vcf.gz', 'g.vcf.gz']) {
        error("parabricks/haplotypecaller: Invalid out_ext: ${out_ext}. Allowed values are: vcf, vcf.gz, g.vcf.gz")
    }
    if (args.tokenize().contains('--gvcf')) {
        error("parabricks/haplotypecaller: Do not pass --gvcf in ext.args, set out_ext to 'g.vcf.gz' instead")
    }
    """
    ${output_cmd}

    # Capture the full version output once and store it in a variable
    pbrun_version_output=\$(pbrun haplotypecaller --version 2>&1)

    # Generate compatible_versions.yml
    cat <<EOF > compatible_versions.yml
    "${task.process}":
        pbrun_version: \$(echo "\$pbrun_version_output" | grep "pbrun:" | awk '{print \$2}')
        compatible_with:
        \$(echo "\$pbrun_version_output" | awk '/Compatible With:/,/^---/{ if (\$1 ~ /^[A-Z]/ && \$1 != "Compatible" && \$1 != "---") { printf "  %s: %s\\n", \$1, \$2 } }')
    EOF
    """
}
