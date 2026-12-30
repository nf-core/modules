process METHALL_REPORT {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7a/7a84f18fc633fff8f8e9f783d122af8848928d82f20b844235a82916b87abfe3/data'
        : 'community.wave.seqera.io/library/methall:0.1.0--36f597ea554ea3b9'}"

    input:
    tuple val(meta), val(samples), path(asm, arity: '1..*', stageAs: 'asm*/*'), path(ped), path(vcf)

    output:
    tuple val(meta), path("*.tsv"), emit: tsv
    tuple val(meta), path("*.bed"), emit: bed
    tuple val("${task.process}"), val('methall'), eval("methall --version"), topic: versions, emit: versions_methall

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (samples.size() != asm.size()) error "METHALL_REPORT: ${samples.size()} sample names for ${asm.size()} asm tables"
    if ("${ped}" == "${prefix}.tsv") error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    def asm_args = [samples, asm].transpose().collect { sample, file -> "--asm '${sample}=${file}'" }.join(' ')
    def ped_arg = ped ? "--ped ${ped}" : ''
    def vcf_arg = vcf ? "--vcf ${vcf}" : ''
    """
    methall report \\
        ${asm_args} \\
        ${ped_arg} \\
        ${vcf_arg} \\
        --prefix ${prefix} \\
        $args
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (samples.size() != asm.size()) error "METHALL_REPORT: ${samples.size()} sample names for ${asm.size()} asm tables"
    if ("${ped}" == "${prefix}.tsv") error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    touch ${prefix}.tsv
    touch ${prefix}.bed
    """
}
