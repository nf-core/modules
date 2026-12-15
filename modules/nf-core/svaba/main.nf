// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVABA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tumorbam: Path,
        tumorbai: Path,
        normalbam: Path?,
        normalbai: Path?,
        fasta: Path,
        fasta_fai: Path,
        bwa_index: Path?,
        dbsnp: Path?,
        dbsnp_tbi: Path,
        regions: Path?,
        svaba_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sv: file("*.svaba.sv.vcf.gz", optional: true),
        indel: file("*.svaba.indel.vcf.gz", optional: true),
        germ_indel: file("*.svaba.germline.indel.vcf.gz", optional: true),
        germ_sv: file("*.svaba.germline.sv.vcf.gz", optional: true),
        som_indel: file("*.svaba.somatic.indel.vcf.gz", optional: true),
        som_sv: file("*.svaba.somatic.sv.vcf.gz", optional: true),
        unfiltered_sv: file("*.svaba.unfiltered.sv.vcf.gz", optional: true),
        unfiltered_indel: file("*.svaba.unfiltered.indel.vcf.gz", optional: true),
        unfiltered_germ_indel: file("*.svaba.unfiltered.germline.indel.vcf.gz", optional: true),
        unfiltered_germ_sv: file("*.svaba.unfiltered.germline.sv.vcf.gz", optional: true),
        unfiltered_som_indel: file("*.svaba.unfiltered.somatic.indel.vcf.gz", optional: true),
        unfiltered_som_sv: file("*.svaba.unfiltered.somatic.sv.vcf.gz", optional: true),
        discordants: file("*.discordants.txt.gz", optional: true),
        raw_calls: file("*.bps.txt.gz"),
        log: file("*.log"),
    )

    script:
    def args = svaba_args ?: ''
    def prefix = output_prefix ?: id
    def bamlist = normalbam ? "-t ${tumorbam} -n ${normalbam}" : "-t ${tumorbam}"
    def dbsnp_cmd = dbsnp ? "--dbsnp-vcf ${dbsnp}" : ""
    def regions_cmd = regions ? "--region ${regions}" : ""
    def bwa = bwa_index ? "cp -s ${bwa_index}/* ." : ""

    """
    ${bwa}

    svaba \\
        run \\
        ${bamlist} \\
        --threads ${task.cpus} \\
        ${dbsnp_cmd} \\
        --id-string ${prefix} \\
        --reference-genome ${fasta} \\
        --g-zip \\
        ${regions_cmd} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo | gzip > ${prefix}.bps.txt.gz
    echo | gzip > ${prefix}.svaba.sv.vcf.gz
    echo | gzip > ${prefix}.svaba.indel.vcf.gz
    echo | gzip > ${prefix}.svaba.germline.indel.vcf.gz
    echo | gzip > ${prefix}.svaba.germline.sv.vcf.gz
    echo | gzip > ${prefix}.svaba.somatic.indel.vcf.gz
    echo | gzip > ${prefix}.svaba.somatic.sv.vcf.gz
    echo | gzip > ${prefix}.unfiltered.sv.vcf.gz
    echo | gzip > ${prefix}.unfiltered.indel.vcf.gz
    echo | gzip > ${prefix}.unfiltered.germline.indel.vcf.gz
    echo | gzip > ${prefix}.unfiltered.germline.sv.vcf.gz
    echo | gzip > ${prefix}.unfiltered.somatic.indel.vcf.gz
    echo | gzip > ${prefix}.unfiltered.somatic.sv.vcf.gz
    echo | gzip > ${prefix}.discondants.txt.gz
    touch ${prefix}.log
    """
}
