process METHALL_ASM {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7a/7a84f18fc633fff8f8e9f783d122af8848928d82f20b844235a82916b87abfe3/data'
        : 'community.wave.seqera.io/library/methall:0.1.0--36f597ea554ea3b9'}"

    input:
    tuple val(meta), val(sample), val(sex), path(values), path(vcf)
    tuple val(meta2), path(map)
    tuple val(meta3), path(cpg_counts)
    tuple val(meta4), path(par_regions)

    output:
    tuple val(meta), path("*.tsv"), emit: tsv
    tuple val("${task.process}"), val('methall'), eval("methall --version"), topic: versions, emit: versions_methall

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if ([values, map, cpg_counts, par_regions].any { file -> "${file}" == "${prefix}.tsv" }) error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    def vcf_arg = vcf ? "--vcf ${vcf}" : ''
    def cpg_counts_arg = cpg_counts ? "--cpg-counts ${cpg_counts}" : ''
    def par_regions_arg = par_regions ? "--par-regions ${par_regions}" : ''
    """
    methall asm \\
        --map ${map} \\
        --values ${values} \\
        --sample '${sample}' \\
        --sex ${sex} \\
        ${vcf_arg} \\
        ${cpg_counts_arg} \\
        ${par_regions_arg} \\
        --output ${prefix}.tsv \\
        $args
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    if ([values, map, cpg_counts, par_regions].any { file -> "${file}" == "${prefix}.tsv" }) error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    touch ${prefix}.tsv
    """
}
