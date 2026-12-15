// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_CONVERT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        fasta: Path?,
        bed: Path?,
        bcftools_convert_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf_gz: file("*.vcf.gz", optional: true),
        vcf: file("*.vcf", optional: true),
        bcf_gz: file("*.bcf.gz", optional: true),
        bcf: file("*.bcf", optional: true),
        hap: file("*.hap.gz", optional: true),
        legend: file("*.legend.gz", optional: true),
        samples: file("*.samples", optional: true),
        index: file("*.{tbi,csi}", optional: true),
    )

    script:
    def args = bcftools_convert_args ?: ''
    def prefix = output_prefix ?: id

    def regions = bed ? "--regions-file ${bed}" : ""
    def reference = fasta ? "--fasta-ref ${fasta}" : ""
    def extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov")
                    ? "vcf"
                    : args.contains("--haplegendsample") || args.contains("-h")
                        ? ""
                        : "vcf.gz"

    def output_cmd = args.contains("--haplegendsample") ? "" : "--output ${prefix}.${extension}"

    if ("${input}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    bcftools convert \\
        ${args} \\
        ${regions} \\
        ${output_cmd} \\
        --threads ${task.cpus} \\
        ${reference} \\
        ${input}
    """

    stub:
    def args = bcftools_convert_args ?: ''
    def prefix = output_prefix ?: id

    def extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov")
                    ? "vcf"
                    : args.contains("--haplegendsample") || args.contains("-h")
                        ? "hap.gz"
                        : "vcf.gz"

    def index_ext = args.contains("--write-index=tbi") || args.contains("-W=tbi")
        ? "tbi"
        : args.contains("--write-index=csi") || args.contains("-W=csi")
            ? "csi"
            : args.contains("--write-index") || args.contains("-W")
                ? "csi"
                : ""

    def create_cmd = extension.endsWith(".gz") ? "echo \"\" | gzip >" : "touch"
    def create_index = extension.endsWith(".gz") && index_ext ==~ /csi|tbi/ ? "touch ${prefix}.${extension}.${index_ext}" : ""

    if ("${input}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    def hap = ""

    if (args.contains('--haplegendsample')) {
        hap = "--haplegendsample"
        prefix = args.replaceFirst(/(?s)^.*?--haplegendsample /, '').replaceFirst(/(?s) .*$/, '')
    }
    """
    if [ -n "${hap}" ] ; then
        echo "" | gzip > ${prefix}.hap.gz
        echo "" | gzip > ${prefix}.legend.gz
        touch ${prefix}.samples
    else
        ${create_cmd} ${prefix}.${extension}
        ${create_index}
    fi
    """
}
