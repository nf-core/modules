// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GRAPHTYPER_GENOTYPE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        bai: Set<Path>,
        ref: Path,
        ref_fai: Path,
        region_file: Path?,
        graphtyper_genotype_args: String?
    )

    output:
    record(
        id: id,
        vcf: files("results/*/*.vcf.gz"),
        tbi: files("results/*/*.vcf.gz.tbi"),
    )

    script:
    def args = graphtyper_genotype_args ?: ''
    def bam_path_text = bam.toSorted().join('\\n')
    def region_text = region_file ? "--region_file ${region_file}" : ""
    if (!region_file && !args.contains("region")) {
        error("GRAPHTYPER_GENOTYPE requires either a region file or a region specified using '--region' in ext.args")
    }
    """
    printf "${bam_path_text}" > bam_list.txt
    graphtyper \\
        genotype \\
        ${ref} \\
        ${args} \\
        --sams bam_list.txt \\
        --threads ${task.cpus} \\
        ${region_text}
    """

    stub:
    """
    mkdir -p results/test
    echo "" | gzip > results/test/region1.vcf.gz
    echo "" | gzip > results/test/region2.vcf.gz
    touch results/test/region1.vcf.gz.tbi
    touch results/test/region2.vcf.gz.tbi
    """
}
