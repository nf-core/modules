// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARAGRAPH_MULTIGRMPY {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        variants: Path,
        variants_index: Path,
        reads: List<Path>,
        reads_index: List<Path>,
        manifest: Path,
        fasta: Path,
        fasta_fai: Path,
        paragraph_multigrmpy_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        json: file("*.json.gz", optional: true),
    )

    script:
    def args = paragraph_multigrmpy_args ?: ''
    def prefix = output_prefix ?: id
    def check_vcf = variants.name.endsWith(".vcf.gz")
        ? "variant=\$(bgzip -d --threads ${task.cpus} --stdout ${variants} | awk '/^#/ {next} {print 1;exit}' || echo 0)"
        : variants.extension == "vcf"
            ? "variant=\$(cat ${variants} | awk '/^#/ {next} {print 1;exit}' || echo 0)"
            : "variant=1"

    if ("${variants}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${variants}" == "${prefix}.json.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    ${check_vcf}

    if [ \$variant -eq 1 ]
    then
        multigrmpy.py \\
            --input ${variants} \\
            --manifest ${manifest} \\
            --output ${prefix} \\
            --reference ${fasta} \\
            --threads ${task.cpus} \\
            ${args}

        mv ${prefix}/genotypes.vcf.gz ${prefix}.vcf.gz
        mv ${prefix}/genotypes.json.gz ${prefix}.json.gz
    else
        echo "${variants} was empty, so the multigrmpy.py process was skipped."
        cp ${variants} ${prefix}.vcf.gz
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${variants}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${variants}" == "${prefix}.json.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    echo "" | gzip > ${prefix}.vcf.gz
    echo "" | gzip > ${prefix}.json.gz
    """
}
