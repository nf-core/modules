// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KRAKENUNIQ_BUILD {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        custom_library_dir: Set<Path>,
        custom_taxonomy_dir: Set<Path>,
        custom_seqid2taxid: Path,
        keep_intermediate: Boolean,
        krakenuniq_build_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs custom_library_dir, 'library/*'
    stageAs custom_taxonomy_dir, 'taxonomy/*'
    stageAs custom_seqid2taxid, 'seqid2taxid.map'

    output:
    record(
        id: id,
        db: file(prefix, type: 'dir'),
    )

    script:
    def args = krakenuniq_build_args ?: ''
    prefix = output_prefix ?: id
    def run_cleanup = keep_intermediate
        ? ""
        : """
    find -L ${prefix} -type f \\
        -not -name "*.kdb" \\
        -not -name "*idx" \\
        -not -name "taxDB" \\
        -not -name "*.counts" \\
        -delete && \\
    find -type d -empty -delete
    """

    """
    mkdir ${prefix} && cp -r library taxonomy ${custom_seqid2taxid} ${prefix}

    krakenuniq-build \\
        ${args} \\
        --threads ${task.cpus} \\
        --db ${prefix}

    rm -r ${prefix}/{library,taxonomy,${custom_seqid2taxid}}
    ${run_cleanup}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}/
    touch ${prefix}/database-build.log
    touch ${prefix}/database.idx
    touch ${prefix}/database.jdb
    touch ${prefix}/database.kdb
    touch ${prefix}/database.kdb.counts
    touch ${prefix}/database.kraken.tsv
    touch ${prefix}/database.report.tsv
    """
}
