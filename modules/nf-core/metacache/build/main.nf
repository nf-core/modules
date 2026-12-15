// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METACACHE_BUILD {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    // optional. Should be [names.dmp, nodes.dmp], plus optionally merged.dmp
    record(
        id: String,
        genome_files: List<Path>,
        taxonomy: List<Path>?,
        seq2taxid: Path?,
        metacache_build_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs genome_files, 'genomes/*'
    stageAs taxonomy, 'taxonomy/*'

    output:
    record(
        id: id,
        db: tuple(file('*.meta'), files('*.cache*')),
    )

    script:
    def args = metacache_build_args ?: ''
    def prefix = output_prefix ?: id
    if (task.cpus > 1) {
        log.warn("'metacache build' cannot be parallelized: ignoring task.cpus > 1")
    }
    def taxonomy_filenames = (taxonomy ?: []).collect { f -> f.fileName.name }.toSorted()
    if (!(!taxonomy || taxonomy_filenames == ['names.dmp', 'nodes.dmp'] || taxonomy_filenames == ['merged.dmp', 'names.dmp', 'nodes.dmp'])) {
        error("taxonomy must be [names.dmp, nodes.dmp], optionally with merged.dmp")
    }
    def taxonomy_args = taxonomy ? "-taxonomy taxonomy" : ''
    def seq2taxid_args = seq2taxid ? "-taxpostmap '${seq2taxid}'" : ''
    """
    metacache \\
        build \\
        ${prefix} \\
        genomes/ \\
        ${taxonomy_args} \\
        ${seq2taxid_args} \\
        ${args}
    """

    stub:
    def args = metacache_build_args ?: ''
    def prefix = output_prefix ?: id
    if (task.cpus > 1) {
        log.warn("'metacache build' cannot be parallelized: ignoring task.cpus > 1")
    }
    def taxonomy_filenames = (taxonomy ?: []).collect { f -> f.fileName.name }.toSorted()
    if (!(!taxonomy || taxonomy_filenames == ['names.dmp', 'nodes.dmp'] || taxonomy_filenames == ['merged.dmp', 'names.dmp', 'nodes.dmp'])) {
        error("taxonomy must be [names.dmp, nodes.dmp], optionally with merged.dmp")
    }
    def n_outputs = args ==~ /-parts\s/ ? args.replaceAll(/^.*\s-parts\s+(\S+).*$/, '$1').toInteger() : 1
    if (!(n_outputs > 0)) {
        error("-parts must be greater than 0")
    }
    """
    touch '${prefix}.meta'
    touch '${prefix}.cache'{0..${n_outputs - 1}}
    """
}
