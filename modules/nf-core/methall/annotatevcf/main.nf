process METHALL_ANNOTATEVCF {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c4/c40d591cb7c105e3f741a851a5b984241816238d39addfaceedcaa2106a704bf/data'
        : 'community.wave.seqera.io/library/htslib_methall:8e78b67e082f19a6'}"

    input:
    tuple val(meta), path(vcf), val(samples), path(asm, arity: '1..*', stageAs: 'asm*/*'), path(ped), path(report), val(xskew_samples), path(xskew, arity: '0..*', stageAs: 'xskew*/*')
    tuple val(meta2), path(par_regions)

    output:
    tuple val(meta), path("*.vcf.gz"), emit: vcf
    tuple val("${task.process}"), val('methall'), eval("methall --version"), topic: versions, emit: versions_methall
    tuple val("${task.process}"), val('bgzip'), eval("bgzip --version | sed '1!d;s/.* //'"), topic: versions, emit: versions_bgzip

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (samples.size() != asm.size()) error "METHALL_ANNOTATEVCF: ${samples.size()} sample names for ${asm.size()} asm tables"
    if (xskew_samples.size() != xskew.size()) error "METHALL_ANNOTATEVCF: ${xskew_samples.size()} sample names for ${xskew.size()} xskew tables"
    if ("${vcf}" in ["${prefix}.vcf", "${prefix}.vcf.gz"]) error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    def asm_args = [samples, asm].transpose().collect { sample, file -> "--asm '${sample}=${file}'" }.join(' ')
    def xskew_args = [xskew_samples, xskew].transpose().collect { sample, file -> "--xskew '${sample}=${file}'" }.join(' ')
    def ped_arg = ped ? "--ped ${ped}" : ''
    def report_arg = report ? "--report ${report}" : ''
    def par_regions_arg = par_regions ? "--par-regions ${par_regions}" : ''
    """
    methall annotate-vcf \\
        --vcf ${vcf} \\
        ${asm_args} \\
        ${ped_arg} \\
        ${report_arg} \\
        ${xskew_args} \\
        ${par_regions_arg} \\
        --output ${prefix}.vcf \\
        $args

    bgzip \\
        $args2 \\
        --threads ${task.cpus} \\
        ${prefix}.vcf
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (samples.size() != asm.size()) error "METHALL_ANNOTATEVCF: ${samples.size()} sample names for ${asm.size()} asm tables"
    if (xskew_samples.size() != xskew.size()) error "METHALL_ANNOTATEVCF: ${xskew_samples.size()} sample names for ${xskew.size()} xskew tables"
    if ("${vcf}" in ["${prefix}.vcf", "${prefix}.vcf.gz"]) error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
