// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TBPROFILER_PROFILE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        tbprofiler_profile_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("bam/*.bam"),
        csv: file("results/*.csv", optional: true),
        json: file("results/*.json"),
        txt: file("results/*.txt", optional: true),
        vcf: file("vcf/*.vcf.gz"),
    )

    script:
    def args = tbprofiler_profile_args ?: ''
    prefix = output_prefix ?: id
    def input_reads = single_end ? "--read1 ${reads.join(' ')}" : "--read1 ${reads[0]} --read2 ${reads[1]}"
    """
    tb-profiler \\
        profile \\
        ${args} \\
        --prefix ${prefix} \\
        --threads ${task.cpus} \\
        ${input_reads}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p bam results vcf
    touch bam/${prefix}.bam
    touch results/${prefix}.results.json
    echo "" | gzip > vcf/${prefix}.targets.csq.vcf.gz
    """
}
