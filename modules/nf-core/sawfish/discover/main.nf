// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAWFISH_DISCOVER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        expected_cn_bed: Path?,
        maf_vcf: Path?,
        cnv_exclude_regions_bed: Path?,
        sawfish_discover_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        assembly_regions: file("${prefix}/assembly.regions.bed"),
        candidate_sv_bcf: file("${prefix}/candidate.sv.bcf"),
        candidate_sv_bcf_csi: file("${prefix}/candidate.sv.bcf.csi"),
        contig_alignment_bam: file("${prefix}/contig.alignment.bam"),
        contig_alignment_bam_csi: file("${prefix}/contig.alignment.bam.csi"),
        copynum_bedgraph: file("${prefix}/copynum.bedgraph", optional: true),
        copynum_mpack: file("${prefix}/copynum.mpack", optional: true),
        debug_breakpoint_clusters: file("${prefix}/debug.breakpoint_clusters.bed"),
        debug_cluster_refinement: file("${prefix}/debug.cluster.refinement.txt"),
        discover_settings: file("${prefix}/discover.settings.json"),
        genome_gclevels: file("${prefix}/genome.gclevels.mpack", optional: true),
        max_depth: file("${prefix}/max.depth.bed"),
        run_stats: file("${prefix}/run.stats.json"),
        sample_gcbias: file("${prefix}/sample.gcbias.mpack", optional: true),
        log: file("${prefix}/sawfish.log"),
        depth_mpack: file("${prefix}/depth.mpack"),
        maf_mpack: file("${prefix}/maf.mpack", optional: true),
        expected_cn: file("${prefix}/expected.copy.number.bed", optional: true),
        discover_dir: file(prefix, type: 'dir'),
    )

    script:
    def args = sawfish_discover_args ?: ""
    prefix = output_prefix ?: id
    def expected_cn = expected_cn_bed ? "--expected-cn ${expected_cn_bed}" : ""
    def maf = maf_vcf ? "--maf ${maf_vcf}" : ""
    def cnv_exclude_regions = cnv_exclude_regions_bed ? "--cnv-excluded-regions ${cnv_exclude_regions_bed}" : ""

    """
    sawfish \\
        discover \\
        --disable-path-canonicalization \\
        --ref ${fasta} \\
        --bam ${bam} \\
        --threads ${task.cpus} \\
        ${args} \\
        ${expected_cn} \\
        ${cnv_exclude_regions} \\
        ${maf} \\
        --output-dir ${prefix}
    """

    stub:
    def args = sawfish_discover_args ?: ''
    prefix = output_prefix ?: id
    def expected_cn = expected_cn_bed ? "touch ${prefix}/expected.copy.number.bed" : ''
    def maf_mpack = maf_vcf ? "touch  ${prefix}/maf.mpack" : ''
    def copynum_files = !args.contains('--disable-cnv')
        ? """
        touch ${prefix}/copynum.bedgraph
        touch ${prefix}/copynum.mpack
        touch ${prefix}/sample.gcbias.mpack
        touch ${prefix}/genome.gclevels.mpack
    """
        : ''

    """
    mkdir -p ${prefix}
    touch ${prefix}/candidate.sv.bcf
    touch ${prefix}/candidate.sv.bcf.csi
    touch ${prefix}/assembly.regions.bed
    touch ${prefix}/contig.alignment.bam
    touch ${prefix}/contig.alignment.bam.csi
    touch ${prefix}/debug.breakpoint_clusters.bed
    touch ${prefix}/debug.cluster.refinement.txt
    touch ${prefix}/discover.settings.json
    touch ${prefix}/max.depth.bed
    touch ${prefix}/run.stats.json
    touch ${prefix}/sawfish.log
    touch ${prefix}/depth.mpack
    touch ${prefix}/copynum.bedgraph
    touch ${prefix}/copynum.mpack
    touch ${prefix}/sample.gcbias.mpack
    touch ${prefix}/genome.gclevels.mpack
    touch ${prefix}/expected.copy.number.bed

    ${copynum_files}
    ${expected_cn}
    ${maf_mpack}
    """
}
