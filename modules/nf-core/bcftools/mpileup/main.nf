// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_MPILEUP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        intervals_mpileup: Path?,
        intervals_call: Path?,
        fasta: Path,
        fai: Path?,
        save_mpileup: Boolean,
        bcftools_mpileup_args: String?,
        bcftools_call_args: String?,
        bcftools_view_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs intervals_mpileup, 'mpileup_intervals/*'
    stageAs intervals_call, 'call_intervals/*'

    output:
    record(
        id: id,
        vcf: file("*.{bcf,vcf}{,.gz}"),
        index: file("*.{tbi,csi}", optional: true),
        stats: file("*stats.txt"),
        mpileup: file("*.mpileup.gz", optional: true),
    )

    script:
    def args = bcftools_mpileup_args ?: ''
    def args2 = bcftools_call_args ?: ''
    def args3 = bcftools_view_args ?: ''
    def prefix = output_prefix ?: id
    def mpileup = save_mpileup ? "| tee ${prefix}.mpileup" : ""
    def bgzip_mpileup = save_mpileup ? "bgzip ${prefix}.mpileup" : ""
    def intervals_mpileup_cmd = intervals_mpileup ? "-T ${intervals_mpileup}" : ""
    def intervals_call_cmd = intervals_call ? "-T ${intervals_call}" : ""
    def extension = args3.contains("--output-type b") || args3.contains("-Ob")
        ? "bcf.gz"
        : args3.contains("--output-type u") || args3.contains("-Ou")
            ? "bcf"
            : args3.contains("--output-type z") || args3.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args3.contains("-Ov")
                    ? "vcf"
                    : "vcf"
    """
    echo "${id}" > sample_name.list

    bcftools \\
        mpileup \\
        --fasta-ref ${fasta} \\
        ${args} \\
        ${bam} \\
        ${intervals_mpileup_cmd} \\
        ${mpileup} \\
        | bcftools call --output-type v ${args2} ${intervals_call_cmd} \\
        | bcftools reheader --samples sample_name.list \\
        | bcftools view --output-file ${prefix}.${extension} ${args3}

    ${bgzip_mpileup}

    bcftools stats ${prefix}.${extension} > ${prefix}.bcftools_stats.txt
    """

    stub:
    def args3 = bcftools_view_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args3.contains("--output-type b") || args3.contains("-Ob")
        ? "bcf.gz"
        : args3.contains("--output-type u") || args3.contains("-Ou")
            ? "bcf"
            : args3.contains("--output-type z") || args3.contains("-Oz")
                ? "vcf.gz"
                : args3.contains("--output-type v") || args3.contains("-Ov")
                    ? "vcf"
                    : "vcf"
    def index = args3.contains("--write-index=tbi") || args3.contains("-W=tbi")
        ? "tbi"
        : args3.contains("--write-index=csi") || args3.contains("-W=csi")
            ? "csi"
            : args3.contains("--write-index") || args3.contains("-W")
                ? "csi"
                : ""
    def create_cmd = extension.endsWith(".gz") ? "echo '' | gzip >" : "touch"
    def create_index = extension.endsWith(".gz") && index ==~ /csi|tbi/ ? "touch ${prefix}.${extension}.${index}" : ""
    def create_mpileup = save_mpileup ? "echo '' | gzip > ${prefix}.mpileup.gz" : ""
    """
    touch ${prefix}.bcftools_stats.txt
    ${create_cmd} ${prefix}.${extension}
    ${create_index}
    ${create_mpileup}
    """
}
