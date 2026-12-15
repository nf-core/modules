// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VAMB_BIN {
    tag id
    label 'process_high'
    label 'process_gpu'

    conda "${task.accelerator ? "${moduleDir}/environment.gpu.yml" : "${moduleDir}/environment.yml"}"

    input:
    record(
        id: String,
        assembly: Path,
        abundance_tsv: Path?,
        bams: List<Path>?,
        taxonomy: Path?,
        vamb_bin_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bams, "bams/*"

    output:
    record(
        id: id,
        bins: files("${prefix}/bins/*.fna.gz", optional: true),
        clusters_metadata: file("${prefix}/vae*_clusters_metadata.tsv"),
        clusters_split: file("${prefix}/vae*_clusters_split.tsv", optional: true),
        clusters_unsplit: file("${prefix}/vae*_clusters_unsplit.tsv"),
        taxometer_results: file("${prefix}/results_taxometer.tsv", optional: true),
        latent_encoding: file("${prefix}/latent.npz", optional: true),
        abundance: file("${prefix}/abundance.npz"),
        composition: file("${prefix}/composition.npz"),
        log: file("${prefix}/log.txt"),
    )

    script:
    if (bams && abundance_tsv) {
        error("ERROR: Both bams and abundance TSV supplied to Vamb! Please only supply one.")
    }
    def args = vamb_bin_args ?: ''
    prefix = output_prefix ?: id
    def mode = taxonomy ? "taxvamb" : "default"
    depth_input = abundance_tsv ? "--abundance_tsv ${abundance_tsv}" : "--bamdir bams/"
    tax_input = taxonomy ? "--taxonomy ${taxonomy}" : ""
    def device = task.accelerator ? '--cuda' : ''
    """
    vamb bin \\
        ${mode} \\
        -p ${task.cpus} \\
        --outdir ${prefix}/ \\
        --fasta ${assembly} \\
        ${depth_input} \\
        ${tax_input} \\
        ${device} \\
        ${args}

    # bins are optional, and the wave images have no `find`, so a null glob does the walking
    shopt -s nullglob
    for file in ${prefix}/bins/*.fna; do
        newname="${prefix}/bins/${prefix}.\$(basename "\$file")"
        mv "\$file" "\$newname"
        gzip "\$newname"
    done
    """

    stub:
    if (bams && abundance_tsv) {
        error("ERROR: Both bams and abundance TSV supplied to Vamb! Please only supply one.")
    }
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/bins

    echo "" | gzip > ${prefix}/bins/${prefix}.1.fna.gz
    echo "" | gzip > ${prefix}/bins/${prefix}.2.fna.gz

    touch ${prefix}/results_taxometer.tsv
    touch ${prefix}/predictor_model.pt
    touch ${prefix}/vae_clusters_metadata.tsv
    touch ${prefix}/vae_clusters_split.tsv
    touch ${prefix}/vae_clusters_unsplit.tsv
    touch ${prefix}/latent.npz
    touch ${prefix}/model.pt
    touch ${prefix}/abundance.npz
    touch ${prefix}/composition.npz
    touch ${prefix}/log.txt
    """
}
