// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CTATSPLICING_STARTOCANCERINTRONS {
    tag id
    label 'process_single'

    container "quay.io/nf-core/ctatsplicing:0.0.3"

    input:
    record(
        id: String,
        split_junction: Path,
        junction: Path,
        bam: Path?,
        bai: Path?,
        genome_lib: Path,
        ctatsplicing_startocancerintrons_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cancer_introns_sorted_bam: file("*.cancer_intron_reads.sorted.bam", optional: true),
        cancer_introns_sorted_bai: file("*.cancer_intron_reads.sorted.bam.bai", optional: true),
        gene_reads_sorted_bam: file("*.gene_reads.sorted.sifted.bam", optional: true),
        gene_reads_sorted_bai: file("*.gene_reads.sorted.sifted.bam.bai", optional: true),
        cancer_introns: file("*.cancer.introns"),
        cancer_introns_prelim: file("*.cancer.introns.prelim"),
        introns: file("*${prefix}.introns"),
        introns_igv_bed: file("*.introns.for_IGV.bed", optional: true),
        igv_html: file("*.ctat-splicing.igv.html", optional: true),
        igv_tracks: file("*.igv.tracks", optional: true),
        chckpts: file("*.chckpts", optional: true),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CTATSPLICING_STARTOCANCERINTRONS module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = ctatsplicing_startocancerintrons_args ?: ''
    prefix = output_prefix ?: id
    def bam_arg = bam ? "--bam_file ${bam}" : ""
    def create_index = bam && !bai ? "samtools index ${bam}" : ""
    """
    ${create_index}

    /usr/local/src/CTAT-SPLICING/STAR_to_cancer_introns.py \\
        --SJ_tab_file ${split_junction} \\
        --chimJ_file ${junction} \\
        ${bam_arg} \\
        --output_prefix ${prefix} \\
        --ctat_genome_lib ${genome_lib} \\
        ${args}
    """

    stub:
    def args = ctatsplicing_startocancerintrons_args ?: ''
    prefix = output_prefix ?: id
    def create_igv_files = args.contains("--vis") ? "touch ${prefix}.introns.for_IGV.bed && touch ${prefix}.ctat-splicing.igv.html && touch ${prefix}.igv.tracks" : ""
    """
    ${create_igv_files}
    touch ${prefix}.cancer_intron_reads.sorted.bam
    touch ${prefix}.cancer_intron_reads.sorted.bam.bai
    touch ${prefix}.gene_reads.sorted.sifted.bam
    touch ${prefix}.gene_reads.sorted.sifted.bam.bai
    touch ${prefix}.cancer.introns
    touch ${prefix}.cancer.introns.prelim
    touch ${prefix}.introns
    touch ${prefix}.chckpts
    """
}
