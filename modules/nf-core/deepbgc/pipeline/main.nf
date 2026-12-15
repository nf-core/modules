// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPBGC_PIPELINE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        genome: Path,
        db: Path,
        deepbgc_pipeline_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        readme: file("${prefix}/README.txt", optional: true),
        log: file("${prefix}/LOG.txt"),
        json: file("${prefix}/${prefix}.antismash.json", optional: true),
        bgc_gbk: file("${prefix}/${prefix}.bgc.gbk", optional: true),
        bgc_tsv: file("${prefix}/${prefix}.bgc.tsv", optional: true),
        full_gbk: file("${prefix}/${prefix}.full.gbk", optional: true),
        pfam_tsv: file("${prefix}/${prefix}.pfam.tsv", optional: true),
        bgc_png: file("${prefix}/evaluation/${prefix}.bgc.png", optional: true),
        pr_png: file("${prefix}/evaluation/${prefix}.pr.png", optional: true),
        roc_png: file("${prefix}/evaluation/${prefix}.roc.png", optional: true),
        score_png: file("${prefix}/evaluation/${prefix}.score.png", optional: true),
    )

    script:
    def args = deepbgc_pipeline_args ?: ''
    prefix = output_prefix ?: id
    """
    export DEEPBGC_DOWNLOADS_DIR=${db}

    deepbgc \\
        pipeline \\
        ${args} \\
        ${genome}

    if [[ "${genome.baseName}/" != "${prefix}/" ]]; then
        mv "${genome.baseName}/" "${prefix}/"
    fi

    for i in \$(find -name '${genome.baseName}*' -type f); do
        mv \$i \${i/${genome.baseName}/${prefix}};
    done
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/evaluation
    touch ${prefix}/README.txt
    touch ${prefix}/LOG.txt
    touch ${prefix}/${prefix}.antismash.json
    touch ${prefix}/${prefix}.bgc.gbk
    touch ${prefix}/${prefix}.bgc.tsv
    touch ${prefix}/${prefix}.full.gbk
    touch ${prefix}/${prefix}.pfam.tsv
    touch ${prefix}/evaluation/${prefix}.bgc.png
    touch ${prefix}/evaluation/${prefix}.pr.png
    touch ${prefix}/evaluation/${prefix}.roc.png
    touch ${prefix}/evaluation/${prefix}.score.png
    """
}
