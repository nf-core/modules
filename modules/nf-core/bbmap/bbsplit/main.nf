// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BBMAP_BBSPLIT {
    tag "$meta.id"
    label 'process_high'
    label 'error_retry'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d9/d9b3afe386472e257b93b0cdef0ac76e9a792ee0787963738e31b49b25efbfa2/data'
        : 'community.wave.seqera.io/library/bbmap_pigz:44cdaf601123e54a'}"

    input:
    tuple val(meta), path(reads)
    tuple val(meta2), path(index, name: 'input_index')
    tuple val(meta3), path(primary_ref)
    tuple val(meta4), val(other_ref_names), path(other_ref_paths)
    val   only_build_index
    val   save_scafstats
    val   save_unmapped
    val   save_bamscript

    output:
    tuple val(meta3), path("bbsplit_index")          , emit: index          , optional: true
    tuple val(meta), path(primary_out)               , emit: primary_fastq  , optional: true
    tuple val(meta), path("${prefix}_*.fastq.gz")    , emit: all_fastq      , optional: true
    tuple val(meta), path(unmapped_out)              , emit: unmapped_fastq , optional: true
    tuple val(meta), path("${prefix}.stats.txt")     , emit: stats          , optional: true
    tuple val(meta), path("${prefix}.scafstats.txt") , emit: scafstats      , optional: true
    tuple val(meta), path("${prefix}.bamscript.sh")  , emit: bamscript      , optional: true
    tuple val(meta), path("${prefix}.log")           , emit: log
    tuple val("${task.process}"), val('bbmap'), eval('bbversion.sh | grep -v "Duplicate cpuset"'), topic: versions, emit: versions_bbmap

    when:
    task.ext.when == null || task.ext.when

    script:
    // No def below: the template only sees variables of the process scope
    args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"

    avail_mem = 3072
    if (!task.memory) {
        log.info '[BBSplit] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.'
    } else {
        avail_mem = (task.memory.mega*0.8).intValue()
    }

    primary_out = meta.single_end ?
        ["${prefix}_primary.fastq.gz"] :
        ["${prefix}_primary_1.fastq.gz", "${prefix}_primary_2.fastq.gz"]
    unmapped_out = meta.single_end ?
        ["${prefix}.unmapped.fastq.gz"] :
        ["${prefix}.unmapped_1.fastq.gz", "${prefix}.unmapped_2.fastq.gz"]

    def ref_names = [other_ref_names].flatten()
    def ref_paths = [other_ref_paths].flatten()
    def has_refs = primary_ref && ref_names && ref_paths
    assert ref_names.size() == ref_paths.size() : "BBMAP_BBSPLIT: got ${ref_names.size()} other reference names but ${ref_paths.size()} other reference paths"
    if (only_build_index) {
        assert has_refs : 'BBMAP_BBSPLIT: building an index needs a primary fasta file along with names and paths of the non-primary fasta files'
    } else {
        assert index || has_refs : 'BBMAP_BBSPLIT: specify either a BBSplit index or a primary fasta file along with names and paths of the non-primary fasta files'
    }

    def build_index = only_build_index || !index
    use_index = !build_index
    def other_refs = ref_names.indexed().collect { idx, name -> "\"ref_${name}=${ref_paths[idx].name}\"" }.join(' ')
    def ref_args = has_refs ? "\"ref_primary=${primary_ref.name}\" ${other_refs}" : ''
    index_files = build_index ? "${ref_args} path=bbsplit_build" : 'path=index_writable'
    fastq_in = only_build_index ? '' : (meta.single_end ? "in=\"${reads[0].name}\"" : "in=\"${reads[0].name}\" in2=\"${reads[1].name}\"")
    fastq_out = only_build_index ? '' : (meta.single_end ? "basename=\"${prefix}_%.fastq.gz\"" : "basename=\"${prefix}_%_#.fastq.gz\"")
    refstats_cmd = only_build_index ? '' : "refstats=\"${prefix}.stats.txt\""
    scafstats_cmd = !only_build_index && save_scafstats ? "scafstats=\"${prefix}.scafstats.txt\"" : ''
    unmapped_cmd = !only_build_index && save_unmapped ? (meta.single_end ? "outu=\"${unmapped_out[0]}\"" : "outu=\"${prefix}.unmapped_#.fastq.gz\"") : ''
    bamscript_cmd = !only_build_index && save_bamscript ? "bs=\"${prefix}.bamscript.sh\"" : ''
    template 'bbsplit.sh'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    primary_out = meta.single_end ?
        ["${prefix}_primary.fastq.gz"] :
        ["${prefix}_primary_1.fastq.gz", "${prefix}_primary_2.fastq.gz"]
    unmapped_out = meta.single_end ?
        ["${prefix}.unmapped.fastq.gz"] :
        ["${prefix}.unmapped_1.fastq.gz", "${prefix}.unmapped_2.fastq.gz"]

    def ref_names = [other_ref_names].flatten()
    def ref_paths = [other_ref_paths].flatten()
    def has_refs = primary_ref && ref_names && ref_paths
    assert ref_names.size() == ref_paths.size() : "BBMAP_BBSPLIT: got ${ref_names.size()} other reference names but ${ref_paths.size()} other reference paths"
    if (only_build_index) {
        assert has_refs : 'BBMAP_BBSPLIT: building an index needs a primary fasta file along with names and paths of the non-primary fasta files'
    } else {
        assert index || has_refs : 'BBMAP_BBSPLIT: specify either a BBSplit index or a primary fasta file along with names and paths of the non-primary fasta files'
    }

    def other_out = ref_names.collect { name ->
        meta.single_end ? ["${prefix}_${name}.fastq.gz"] : ["${prefix}_${name}_1.fastq.gz", "${prefix}_${name}_2.fastq.gz"]
    }
    def touch_fastq = only_build_index ? '' : (primary_out + other_out.flatten()).collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n')
    def touch_index = only_build_index || !index ? 'mkdir -p bbsplit_index' : ''
    def touch_stats = only_build_index ? '' : "touch \"${prefix}.stats.txt\""
    def touch_scafstats = !only_build_index && save_scafstats ? "touch \"${prefix}.scafstats.txt\"" : ''
    def touch_unmapped = !only_build_index && save_unmapped ? unmapped_out.collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n') : ''
    def touch_bamscript = !only_build_index && save_bamscript ? "touch \"${prefix}.bamscript.sh\"" : ''
    """
    $touch_index
    $touch_fastq
    $touch_stats
    $touch_scafstats
    $touch_unmapped
    $touch_bamscript
    touch "${prefix}.log"
    """
}
