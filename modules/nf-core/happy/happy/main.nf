// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HAPPY_HAPPY {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query_vcf: Path,
        truth_vcf: Path,
        regions_bed: Path?,
        targets_bed: Path?,
        fasta: Path,
        fasta_fai: Path,
        false_positives_bed: Path?,
        stratification_tsv: Path?,
        stratification_beds: Set<Path>?,
        happy_happy_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        summary_csv: file('*.summary.csv'),
        roc_all_csv: file('*.roc.all.csv.gz'),
        roc_indel_locations_csv: file('*.roc.Locations.INDEL.csv.gz'),
        roc_indel_locations_pass_csv: file('*.roc.Locations.INDEL.PASS.csv.gz'),
        roc_snp_locations_csv: file('*.roc.Locations.SNP.csv.gz'),
        roc_snp_locations_pass_csv: file('*.roc.Locations.SNP.PASS.csv.gz'),
        extended_csv: file('*.extended.csv'),
        runinfo: file('*.runinfo.json'),
        metrics_json: file('*.metrics.json.gz'),
        vcf: file('*.vcf.gz', optional: true),
        tbi: file('*.tbi', optional: true),
    )

    script:
    def args = happy_happy_args ?: ''
    def prefix = output_prefix ?: id
    def regions = regions_bed ? "-R ${regions_bed}" : ""
    def targets = targets_bed ? "-T ${targets_bed}" : ""
    def false_positives = false_positives_bed ? "--false-positives ${false_positives_bed}" : ""
    def stratification = stratification_tsv && stratification_beds ? "--stratification ${stratification_tsv}" : ""
    """
    hap.py \\
        ${truth_vcf} \\
        ${query_vcf} \\
        ${args} \\
        --reference ${fasta} \\
        --threads ${task.cpus} \\
        ${regions} \\
        ${targets} \\
        ${false_positives} \\
        ${stratification} \\
        -o ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.roc.all.csv.gz
    echo "" | gzip > ${prefix}.roc.Locations.INDEL.csv.gz
    echo "" | gzip > ${prefix}.roc.Locations.INDEL.PASS.csv.gz
    echo "" | gzip > ${prefix}.roc.Locations.SNP.csv.gz
    echo "" | gzip > ${prefix}.roc.Locations.SNP.PASS.csv.gz
    echo "" | gzip > ${prefix}.metrics.json.gz
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    touch ${prefix}.summary.csv
    touch ${prefix}.extended.csv
    touch ${prefix}.runinfo.json

    """
}
