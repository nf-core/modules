// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GTDBTK_CLASSIFYWF {
    tag id
    label 'process_high_memory'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bins: Set<Path>,
        db: Path,
        use_pplacer_scratch_dir: Boolean?,
        gtdbtk_classifywf_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bins, 'bins/*'

    output:
    record(
        id: id,
        gtdb_outdir: file(prefix, type: 'dir'),
        summary: files("${prefix}/classify/*.summary.tsv"),
        tree: files("${prefix}/classify/*.classify.tree", optional: true),
        markers: files("${prefix}/identify/*.markers_summary.tsv", optional: true),
        msa: file("${prefix}/align/*.msa.fasta.gz", optional: true),
        user_msa: file("${prefix}/align/*.user_msa.fasta.gz", optional: true),
        filtered: files("${prefix}/align/*.filtered.tsv", optional: true),
        failed: file("${prefix}/identify/*.failed_genomes.tsv", optional: true),
        log: file("${prefix}/${prefix}.log"),
        warnings: file("${prefix}/${prefix}.warnings.log"),
    )

    script:
    def args = gtdbtk_classifywf_args ?: ''
    prefix = output_prefix ?: id
    def pplacer_scratch = use_pplacer_scratch_dir ? "--scratch_dir pplacer_tmp" : ""
    """
    export GTDBTK_DATA_PATH="\$(find -L ${db} -name 'metadata' -type d -exec dirname {} \\;)"

    if [ "${pplacer_scratch}" != "" ] ; then
        mkdir pplacer_tmp
    fi

    gtdbtk classify_wf \\
        ${args} \\
        --genome_dir bins \\
        --prefix "${prefix}" \\
        --out_dir ${prefix} \\
        --cpus ${task.cpus} \\
        ${pplacer_scratch}

    mv ${prefix}/gtdbtk.log "${prefix}/${prefix}.log"
    mv ${prefix}/gtdbtk.warnings.log "${prefix}/${prefix}.warnings.log"
    """

    stub:
    prefix = output_prefix ?: id
    """
    export GTDBTK_DATA_PATH="\$(find -L ${db} -name 'metadata' -type d -exec dirname {} \\;)"

    mkdir ${prefix}
    mkdir ${prefix}/identify
    mkdir ${prefix}/classify
    mkdir ${prefix}/align

    touch ${prefix}/classify/${prefix}.ar53.summary.tsv
    touch ${prefix}/classify/${prefix}.bac120.summary.tsv
    touch ${prefix}/classify/${prefix}.ar53.classify.tree
    touch ${prefix}/classify/${prefix}.bac120.classify.tree

    touch ${prefix}/identify/${prefix}.ar53.markers_summary.tsv
    touch ${prefix}/identify/${prefix}.bac120.markers_summary.tsv

    echo "" | gzip > ${prefix}/align/${prefix}.ar53.msa.fasta.gz
    echo "" | gzip > ${prefix}/align/${prefix}.bac120.user_msa.fasta.gz
    touch ${prefix}/align/${prefix}.ar53.filtered.tsv
    touch ${prefix}/align/${prefix}.bac120.filtered.tsv

    touch ${prefix}/${prefix}.log
    touch ${prefix}/${prefix}.warnings.log
    touch ${prefix}/${prefix}.failed_genomes.tsv
    """
}
