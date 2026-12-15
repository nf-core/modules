// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AARDVARK_COMPARE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query_vcf: Path,
        query_vcf_tbi: Path,
        truth_vcf: Path,
        truth_vcf_tbi: Path,
        regions_bed: Path,
        fasta: Path,
        stratification_tsv: Path?,
        stratification_beds: Set<Path>?,
        aardvark_compare_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        summary: file('*.summary.tsv'),
        labelled_truth: file('*.truth.vcf.gz'),
        labelled_query: file('*.query.vcf.gz'),
        runinfo: file('*.json'),
        region_sequences: file('*.region_sequences.tsv.gz'),
        region_summary: file('*.region_summary.tsv.gz'),
    )

    script:
    def args = aardvark_compare_args ?: ''
    def prefix = output_prefix ?: id
    def stratification = stratification_tsv && stratification_beds ? "--stratification ${stratification_tsv}" : ""
    """
    aardvark compare \\
        --threads ${task.cpus} \\
        --reference ${fasta} \\
        --truth-vcf ${truth_vcf} \\
        --query-vcf ${query_vcf} \\
        --regions ${regions_bed} \\
        ${stratification} \\
        --output-dir ${prefix} \\
        --output-debug ${prefix} \\
        ${args}

    for f in ${prefix}/*; do
        mv "\$f" "${prefix}.\${f##*/}"
    done

    """

    stub:
    def args = aardvark_compare_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    echo "" | gzip > ${prefix}.truth.vcf.gz
    echo "" | gzip > ${prefix}.query.vcf.gz
    echo "" | gzip > ${prefix}.region_sequences.tsv.gz
    echo "" | gzip > ${prefix}.region_summary.tsv.gz
    touch ${prefix}.summary.tsv
    touch ${prefix}.cli_settings.json
    """
}
