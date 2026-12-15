// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BBMAP_BBDUK {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        contaminants: List<Path>?,
        barcodes: List<Path>?,
        sideref: List<Path>?,
        recal_sam: List<Path>?,
        recal_matrices: Path?,
        save_matched: Boolean,
        save_singletons: Boolean,
        save_stats: Boolean,
        save_hists: Boolean,
        save_kmers: Boolean,
        save_side: Boolean,
        bbmap_bbduk_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs recal_matrices, 'ref'

    output:
    record(
        id: id,
        reads: files(reads_glob),
        log: file("${prefix}.bbduk.log"),
        matched_reads: files(matched_glob, optional: true),
        singleton_reads: file("${prefix}.singletons.fastq.gz", optional: true),
        stats: file("${prefix}.stats.txt", optional: true),
        refstats: file("${prefix}.refstats.txt", optional: true),
        rpkm: file("${prefix}.rpkm.txt", optional: true),
        histograms: files("{${hists_out.join(',')}}", optional: true),
        kmers: file("${prefix}.kmers.fasta", optional: true),
        side_reads: file("${prefix}.side.fastq.gz", optional: true),
        recal_matrices: file(matrices_out, optional: true),
    )

    script:
    def args = bbmap_bbduk_args ?: ''
    prefix = output_prefix ?: id
    reads_out = single_end
        ? ["${prefix}.trimmed.fastq.gz"]
        : ["${prefix}_1.trimmed.fastq.gz", "${prefix}_2.trimmed.fastq.gz"]
    matched_out = single_end
        ? ["${prefix}.matched.fastq.gz"]
        : ["${prefix}_1.matched.fastq.gz", "${prefix}_2.matched.fastq.gz"]
    reads_glob = single_end ? reads_out[0] : "{${reads_out.join(',')}}"
    matched_glob = single_end ? matched_out[0] : "{${matched_out.join(',')}}"
    def hist_names = ['bhist', 'qhist', 'qchist', 'aqhist', 'bqhist', 'lhist', 'phist', 'gchist', 'enthist', 'khist', 'khistout']
    hists_out = hist_names.collect { name -> "${prefix}.${name}.txt" }
    // BBDuk writes the recalibration matrices to ./ref only when it builds them from a mapped sam file
    if (recal_sam && recal_matrices) {
        error("BBMAP_BBDUK: give recal_sam or recal_matrices, not both; BBDuk would overwrite the staged matrices in ./ref")
    }
    matrices_out = recal_sam ? 'ref' : 'ref.not_written'
    def output_names = (reads_out + matched_out + hists_out.toList() + ["${prefix}.bbduk.log", "${prefix}.singletons.fastq.gz", "${prefix}.stats.txt", "${prefix}.refstats.txt", "${prefix}.rpkm.txt", "${prefix}.kmers.fasta", "${prefix}.side.fastq.gz"])
    if ((reads + (contaminants ?: []) + (barcodes ?: []) + (sideref ?: []) + (recal_sam ?: [])).any { input_file -> input_file.name in output_names }) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def raw = single_end ? "in=\"${reads[0].name}\"" : "in1=\"${reads[0].name}\" in2=\"${reads[1].name}\""
    def trimmed = single_end ? "out=\"${reads_out[0]}\"" : "out1=\"${reads_out[0]}\" out2=\"${reads_out[1]}\""
    def matched = !save_matched ? '' : single_end ? "outm=\"${matched_out[0]}\"" : "outm=\"${matched_out[0]}\" outm2=\"${matched_out[1]}\""
    def singletons = save_singletons && !single_end ? "outs=\"${prefix}.singletons.fastq.gz\"" : ''
    def stats = save_stats ? "stats=\"${prefix}.stats.txt\"" : ''
    // refstats fails with a NullPointerException when no reference is given
    def refstats = save_stats && contaminants ? "refstats=\"${prefix}.refstats.txt\"" : ''
    def rpkm = save_stats && contaminants ? "rpkm=\"${prefix}.rpkm.txt\"" : ''
    def hists = save_hists ? hist_names.collect { name -> "${name}=\"${prefix}.${name}.txt\"" }.join(' ') : ''
    def kmers = save_kmers ? "dump=\"${prefix}.kmers.fasta\"" : ''
    def side = save_side ? "sideout=\"${prefix}.side.fastq.gz\"" : ''
    def side_ref = sideref ? "sideref=\"${sideref[0].name}\"" : ''
    def sam_in = recal_sam ? "sam=\"${recal_sam.join(',')}\"" : ''
    def barcodes_in = barcodes ? "barcodes=\"${barcodes.join(',')}\"" : ''
    def contaminants_fa = contaminants ? "ref=\"${contaminants.join(',')}\"" : ''
    """
    bbduk.sh \\
        -Xmx${task.memory.toGiga()}g \\
        ${raw} \\
        ${trimmed} \\
        ${matched} \\
        ${singletons} \\
        ${stats} \\
        ${refstats} \\
        ${rpkm} \\
        ${hists} \\
        ${kmers} \\
        ${side} \\
        ${side_ref} \\
        ${sam_in} \\
        ${barcodes_in} \\
        threads=${task.cpus} \\
        ${args} \\
        ${contaminants_fa} \\
        &> "${prefix}.bbduk.log"
    """

    stub:
    prefix = output_prefix ?: id
    reads_out = single_end
        ? ["${prefix}.trimmed.fastq.gz"]
        : ["${prefix}_1.trimmed.fastq.gz", "${prefix}_2.trimmed.fastq.gz"]
    matched_out = single_end
        ? ["${prefix}.matched.fastq.gz"]
        : ["${prefix}_1.matched.fastq.gz", "${prefix}_2.matched.fastq.gz"]
    reads_glob = single_end ? reads_out[0] : "{${reads_out.join(',')}}"
    matched_glob = single_end ? matched_out[0] : "{${matched_out.join(',')}}"
    def hist_names = ['bhist', 'qhist', 'qchist', 'aqhist', 'bqhist', 'lhist', 'phist', 'gchist', 'enthist', 'khist', 'khistout']
    hists_out = hist_names.collect { name -> "${prefix}.${name}.txt" }
    if (recal_sam && recal_matrices) {
        error("BBMAP_BBDUK: give recal_sam or recal_matrices, not both; BBDuk would overwrite the staged matrices in ./ref")
    }
    matrices_out = recal_sam ? 'ref' : 'ref.not_written'
    def output_names = (reads_out + matched_out + hists_out.toList() + ["${prefix}.bbduk.log", "${prefix}.singletons.fastq.gz", "${prefix}.stats.txt", "${prefix}.refstats.txt", "${prefix}.rpkm.txt", "${prefix}.kmers.fasta", "${prefix}.side.fastq.gz"])
    if ((reads + (contaminants ?: []) + (barcodes ?: []) + (sideref ?: []) + (recal_sam ?: [])).any { input_file -> input_file.name in output_names }) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def matrix_names = ['pmatrix', 'qb012matrix', 'qb123matrix', 'qb234matrix', 'qbpmatrix'].collectMany { matrix -> ["${matrix}_p0", "${matrix}_p1"] }
    def touch_reads = reads_out.collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n')
    def touch_matched = save_matched ? matched_out.collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n') : ''
    def touch_singletons = save_singletons && !single_end ? "echo '' | gzip > \"${prefix}.singletons.fastq.gz\"" : ''
    def touch_stats = save_stats ? "touch \"${prefix}.stats.txt\"" : ''
    def touch_refstats = save_stats && contaminants ? "touch \"${prefix}.refstats.txt\"" : ''
    def touch_rpkm = save_stats && contaminants ? "touch \"${prefix}.rpkm.txt\"" : ''
    def touch_hists = save_hists ? hists_out.collect { hist_file -> "touch \"${hist_file}\"" }.join('\n') : ''
    def touch_kmers = save_kmers ? "touch \"${prefix}.kmers.fasta\"" : ''
    def touch_side = save_side ? "echo '' | gzip > \"${prefix}.side.fastq.gz\"" : ''
    def touch_matrices = recal_sam ? "mkdir -p ref/qual\n" + matrix_names.collect { matrix -> "echo '' | gzip > \"ref/qual/${matrix}.txt.gz\"" }.join('\n') : ''
    """
    touch "${prefix}.bbduk.log"
    ${touch_reads}
    ${touch_matched}
    ${touch_singletons}
    ${touch_stats}
    ${touch_refstats}
    ${touch_rpkm}
    ${touch_hists}
    ${touch_kmers}
    ${touch_side}
    ${touch_matrices}
    """
}
