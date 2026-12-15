// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_POSTPROCESSGERMLINECNVCALLS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        calls: List<Path>?,
        model: List<Path>?,
        ploidy: Path?,
        gatk4_postprocessgermlinecnvcalls_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        intervals: file("*_genotyped_intervals.vcf.gz", optional: true),
        segments: file("*_genotyped_segments.vcf.gz", optional: true),
        denoised: file("*_denoised.tsv", optional: true),
    )

    script:
    def args = gatk4_postprocessgermlinecnvcalls_args ?: ''
    prefix = output_prefix ?: id
    def calls_command = calls ? calls.collect { call -> "--calls-shard-path ${call}" }.join(' ') : ""
    def model_command = model ? model.collect { mode -> "--model-shard-path ${mode}" }.join(' ') : ""
    def ploidy_command = ploidy ? "--contig-ploidy-calls ${ploidy}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK PostProcessGermlineCnvCalls] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    export THEANO_FLAGS="base_compiledir=\$PWD"
    export PYTENSOR_FLAGS="base_compiledir=\$PWD"
    export MPLCONFIGDIR="\$PWD"
    export XDG_CACHE_HOME="\$PWD"

    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        PostprocessGermlineCNVCalls \\
        ${calls_command} \\
        ${model_command} \\
        ${ploidy_command} \\
        ${args} \\
        --output-genotyped-intervals ${prefix}_genotyped_intervals.vcf.gz \\
        --output-genotyped-segments ${prefix}_genotyped_segments.vcf.gz \\
        --output-denoised-copy-ratios ${prefix}_denoised.tsv
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}_genotyped_intervals.vcf.gz
    echo "" | gzip > ${prefix}_genotyped_segments.vcf.gz
    touch ${prefix}_denoised.tsv
    """
}
