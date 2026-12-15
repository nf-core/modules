// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVDB_MERGE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcfs: List<Path>,
        input_priority: List<String>?,
        sort_inputs: Boolean?,
        svdb_merge_args: String?,
        bcftools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.{vcf,vcf.gz,bcf,bcf.gz}"),
        tbi: file("*.tbi", optional: true),
        csi: file("*.csi", optional: true),
    )

    script:
    def args = svdb_merge_args ?: ''
    def args2 = bcftools_args ?: ''
    def prefix = output_prefix ?: id

    // Ensure priority list matches the number of VCFs if priority is provided
    if (input_priority && vcfs.size() != input_priority.size()) {
        error("If priority is used, one tag per VCF is needed")
    }
    def vcf_list = vcfs
    def prio = ""
    def input = []

    if (input_priority) {
        def order = (0..<vcf_list.size()).collect { index -> index }.toList()

        if (sort_inputs) {
            order = order.toSorted { index -> vcf_list[index].name }
        }

        prio = "--priority ${input_priority.join(',')}"
        input = order.collect { index -> "${vcf_list[index]}:${input_priority[index]}" }.toList()
    }
    else {
        if (sort_inputs) {
            vcf_list = vcf_list.toSorted { vcf_file -> vcf_file.name }
        }

        prio = ""
        input = vcf_list.collect { vcf -> "${vcf}" }.toList()
    }
    // Convert from list to string
    def input_vcfs = input.join(' ')

    def extension = args2.contains("--output-type b") || args2.contains("-Ob")
        ? "bcf.gz"
        : args2.contains("--output-type u") || args2.contains("-Ou")
            ? "bcf"
            : args2.contains("--output-type z") || args2.contains("-Oz")
                ? "vcf.gz"
                : args2.contains("--output-type v") || args2.contains("-Ov")
                    ? "vcf"
                    : "vcf.gz"
    """
    svdb \\
        --merge \\
        ${args} \\
        ${prio} \\
        --vcf ${input_vcfs} |\\
        bcftools view \\
            ${args2} \\
            --threads ${task.cpus} \\
            --output ${prefix}.${extension}

    """

    stub:
    def prefix = output_prefix ?: id
    def args2 = bcftools_args ?: ''
    def extension = args2.contains("--output-type b") || args2.contains("-Ob")
        ? "bcf.gz"
        : args2.contains("--output-type u") || args2.contains("-Ou")
            ? "bcf"
            : args2.contains("--output-type z") || args2.contains("-Oz")
                ? "vcf.gz"
                : args2.contains("--output-type v") || args2.contains("-Ov")
                    ? "vcf"
                    : "vcf.gz"
    def index_type = args2.contains("--write-index=tbi") || args2.contains("-W=tbi")
        ? "tbi"
        : args2.contains("--write-index=csi") || args2.contains("-W=csi")
            ? "csi"
            : args2.contains("--write-index") || args2.contains("-W")
                ? "csi"
                : ""
    def create_cmd = extension.endsWith(".gz") ? "echo '' | gzip >" : "touch"
    def create_index = extension.endsWith(".gz") && index_type ==~ /csi|tbi/ ? "touch ${prefix}.${extension}.${index_type}" : ""
    """
    ${create_cmd} ${prefix}.${extension}
    ${create_index}

    """
}
