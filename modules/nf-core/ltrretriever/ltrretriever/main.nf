// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process LTRRETRIEVER_LTRRETRIEVER {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/48/48502215fde60c82fe83d249a766daaa4b6cf5a7bb1b3930dd314759974c78f2/data'
        : 'community.wave.seqera.io/library/ltr_retriever_cd-hit_hmmer_repeatmasker_pruned:f6ef46d229390cd3'}"

    input:
    tuple val(meta), path(genome)
    path(harvest)
    path(finder)
    path(mgescan)
    path(non_tgca)

    output:
    tuple val(meta), path("*.log")              , emit: log
    tuple val(meta), path("${prefix}.pass.list"), emit: pass_list       , optional: true
    tuple val(meta), path("*.pass.list.gff3")   , emit: pass_list_gff   , optional: true
    tuple val(meta), path("*.LTRlib.fa")        , emit: ltrlib          , optional: true
    tuple val(meta), path("${prefix}.out")      , emit: annotation_out  , optional: true
    tuple val(meta), path("*.out.gff3")         , emit: annotation_gff  , optional: true
    tuple val("${task.process}"), val("LTR_retriever"), eval("LTR_retriever -h 2>&1 | sed '/### LTR_retriever v/!d;s/.*v//;s/ .*//'"), emit: versions_ltr_retriever, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args            = task.ext.args     ?: ''
    prefix              = task.ext.prefix   ?: "${meta.id}"
    def inharvest       = harvest           ? "-inharvest $harvest" : ''
    def infinder        = finder            ? "-infinder $finder"   : ''
    def inmgescan       = mgescan           ? "-inmgescan $mgescan" : ''
    def non_tgca_file   = non_tgca          ? "-nonTGCA $non_tgca"  : ''
    """
    LTR_retriever \\
        -genome ${genome} \\
        ${inharvest} \\
        ${infinder} \\
        ${inmgescan} \\
        ${non_tgca_file} \\
        -threads ${task.cpus} \\
        ${args} \\
        &> >(tee "${prefix}.log" 2>&1) \\
        || echo "Errors from LTR_retriever printed to ${prefix}.log"

    mv "${genome}.mod.pass.list"       "${prefix}.pass.list"       || echo ".pass.list was not produced"
    mv "${genome}.mod.pass.list.gff3"  "${prefix}.pass.list.gff3"  || echo ".pass.list.gff3 was not produced"
    mv "${genome}.mod.LTRlib.fa"       "${prefix}.LTRlib.fa"       || echo ".LTRlib.fa was not produced"
    mv "${genome}.mod.out"             "${prefix}.out"             || echo ".out was not produced"
    mv "${genome}.mod.out.gff3"        "${prefix}.out.gff3"        || echo ".out.gff3 was not produced"
    """

    stub:
    def args            = task.ext.args             ?: ''
    prefix              = task.ext.prefix           ?: "${meta.id}"
    def touch_out       = args.contains('-noanno')  ? '' : "touch ${prefix}.out"
    def touch_out_gff   = args.contains('-noanno')  ? '' : "touch ${prefix}.out.gff3"
    """
    touch "${prefix}.log"
    touch "${prefix}.pass.list"
    touch "${prefix}.pass.list.gff3"
    touch "${prefix}.LTRlib.fa"
    $touch_out
    $touch_out_gff
    """
}
