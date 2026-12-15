// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEAGLE5_BEAGLE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    // Including `region` to prevent errors with multi-chromosome VCFs and single-chromosome reference panels.
    // This enhances clarity and simplifies implementation in the subworkflow.
    record(
        id: String,
        vcf: Path,
        vcf_index: Path,
        refpanel: Path?,
        refpanel_index: Path?,
        genmap: Path?,
        exclsamples: Path?,
        exclmarkers: Path?,
        region: String?,
        beagle5_beagle_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        log: file("*.log"),
    )

    script:
    def args = beagle5_beagle_args ?: ''
    def prefix = output_prefix ?: "${id}.bglout"

    def ref_command = refpanel ? "ref=${refpanel}" : ""
    def map_command = genmap ? "map=${genmap}" : ""
    def region_cmd = region ? "chrom=${region}" : ""

    def excludesamples_command = exclsamples ? "excludesamples=${exclsamples}" : ""
    def excludemarkers_command = exclmarkers ? "excludemarkers=${exclmarkers}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[beagle] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }

    """
    beagle -Xmx${avail_mem}M \\
        gt=${vcf} \\
        out=${prefix} \\
        ${args} \\
        ${ref_command} \\
        ${map_command} \\
        ${region_cmd} \\
        ${excludesamples_command} \\
        ${excludemarkers_command}
    """

    stub:
    def prefix = output_prefix ?: "${id}.bglout"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.log
    """
}
