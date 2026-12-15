// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRGT_MERGE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcfs: List<Path>,
        tbis: List<Path>,
        fasta: Path?,
        fai: Path?,
        trgt_merge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.{vcf,vcf.gz,bcf,bcf.gz}"),
        index: file("*.{tbi,csi}", optional: true),
    )

    script:
    def args = trgt_merge_args ?: ''
    def prefix = output_prefix ?: id
    def input = (vcfs.size() > 1) ? vcfs.toSorted { vcf -> vcf.name } : vcfs
    def extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov")
                    ? "vcf"
                    : "vcf"
    def output = args.contains("--output ") || args.contains("--output=") || args.contains("-o ") ? "" : "--output ${prefix}.${extension}"
    def reference = fasta ? "--genome ${fasta}" : ""

    """
    trgt merge \\
        --threads ${task.cpus} \\
        ${args} \\
        ${reference} \\
        ${output} \\
        --vcf ${input.join(' ')}
    """

    stub:
    def args = trgt_merge_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov")
                    ? "vcf"
                    : "vcf"
    def create_cmd = extension.endsWith(".gz") ? "echo '' | gzip >" : "touch"
    def index_type = extension == "vcf.gz" ? "tbi" : extension == "bcf.gz" ? "csi" : ''
    def create_index = args.contains("--write-index") && extension.endsWith(".gz") ? "touch ${prefix}.${extension}.${index_type}" : ''
    """
    ${create_cmd} ${prefix}.${extension}
    ${create_index}
    """
}
