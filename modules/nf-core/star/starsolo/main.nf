// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STAR_STARSOLO {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        solotype: String,
        reads: List<Path>,
        manifest: Path?,
        opt_whitelist: List<Path>?,
        index: Path,
        gtf: Path?,
        splice_junction: Path?,
        star_starsolo_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        counts: file("${prefix}.Solo.out", type: 'dir'),
        raw_counts: file("${prefix}.Solo.out/Gene/raw", type: 'dir'),
        filtered_counts: file("${prefix}.Solo.out/Gene/filtered", type: 'dir', optional: true),
        raw_genefull: file("${prefix}.Solo.out/GeneFull/raw", type: 'dir', optional: true),
        filtered_genefull: file("${prefix}.Solo.out/GeneFull/filtered", type: 'dir', optional: true),
        raw_velocyto: file("${prefix}.Solo.out/Velocyto/raw", type: 'dir', optional: true),
        filtered_velocyto: file("${prefix}.Solo.out/Velocyto/filtered", type: 'dir', optional: true),
        log_final: file("${prefix}.Log.final.out"),
        log_out: file("${prefix}.Log.out"),
        log_progress: file("${prefix}.Log.progress.out"),
        summary: file("${prefix}.Solo.out/Gene/Summary.csv", optional: true),
        bam_sorted: file("${prefix}.Aligned.sortedByCoord.out.bam", optional: true),
        bam_transcript: file("${prefix}.Aligned.toTranscriptome.out.bam", optional: true),
        bam_unsorted: file("${prefix}.Aligned.out.bam", optional: true),
        tab: files("${prefix}*.tab", optional: true),
        sam: file("${prefix}.Aligned.out.sam", optional: true),
        fastq: files("${prefix}.unmapped_*.fastq.gz", optional: true),
        chimeric_junction: file("${prefix}.Chimeric.out.junction", optional: true),
        wig: files("*.wig", optional: true),
        bedgraph: files("*.bg", optional: true),
    )

    script:
    def args = star_starsolo_args ?: ''
    prefix = output_prefix ?: id
    def gtf_arg = gtf ? "--sjdbGTFfile ${gtf}" : ""
    def forward = (0..<reads.size()).findAll { ix -> ix % 2 == 0 }.collect { ix -> reads[ix] }.toList()
    def reverse = (0..<reads.size()).findAll { ix -> ix % 2 == 1 }.collect { ix -> reads[ix] }.toList()
    zcat = reads[0].getExtension() == "gz" ? "--readFilesCommand zcat" : ""
    def splice_junction_arg = splice_junction ? "--sjdbFileChrStartEnd ${splice_junction}" : ""
    def whitelist_args = opt_whitelist ? "--soloCBwhitelist ${opt_whitelist.join(' ')}" : "--soloCBwhitelist None"
    if (solotype == "SmartSeq") {
        read_files_in = "--readFilesManifest ${manifest}"
    }
    else if (solotype in ["CB_UMI_Simple", "CB_UMI_Complex"]) {
        if (reads.size() % 2 != 0) {
            error("CB_UMI reads must come in pairs (got ${reads.size()} files)")
        }
        read_files_in = "--readFilesIn ${reverse.join(",")} ${forward.join(",")}"
    }
    else {
        error("Unknown solotype (${solotype})")
    }

    """
    STAR \\
        --genomeDir ${index} \\
        ${read_files_in} ${zcat} \\
        --runThreadN ${task.cpus} \\
        --outFileNamePrefix ${prefix}. \\
        --soloType ${solotype} \\
        ${whitelist_args} ${gtf_arg} ${splice_junction_arg} \\
        ${args}

    if [ -d ${prefix}.Solo.out ]; then
        find ${prefix}.Solo.out \\( -name "*.tsv" -o -name "*.mtx" \\) -exec gzip {} \\;
    fi
    if [ -f ${prefix}.Unmapped.out.mate1 ]; then
        mv ${prefix}.Unmapped.out.mate1 ${prefix}.unmapped_1.fastq
        gzip ${prefix}.unmapped_1.fastq
    fi
    if [ -f ${prefix}.Unmapped.out.mate2 ]; then
        mv ${prefix}.Unmapped.out.mate2 ${prefix}.unmapped_2.fastq
        gzip ${prefix}.unmapped_2.fastq
    fi
    """

    stub:
    prefix = output_prefix ?: id
    def args = star_starsolo_args ?: ''
    def args_list = (args =~ /[^\s]+/).collect()
    def feature_idx = args_list.indexOf('--soloFeatures')

    def solo_features = feature_idx >= 0
        ? args_list.subList(
            feature_idx + 1,
            args_list.findIndexOf(feature_idx + 1) { arg -> arg.startsWith('--') } < 0
                ? args_list.size()
                : args_list.findIndexOf(feature_idx + 1) { arg -> arg.startsWith('--') },
        )
        : ['Gene']
    def solo_cell_filter = args.contains('--soloCellFilter')
        ? args.replaceFirst(/(?s)^.*?--soloCellFilter/, '').trim().tokenize()[0]
        : 'CellRanger2.2'

    def touch_solo = solo_features
        .collect { feature ->
            def touch_raw = """
                mkdir -p ${prefix}.Solo.out/${feature}/raw
                echo "" | gzip > ${prefix}.Solo.out/${feature}/raw/matrix.mtx.gz
                echo "" | gzip > ${prefix}.Solo.out/${feature}/raw/barcodes.tsv.gz
                echo "" | gzip > ${prefix}.Solo.out/${feature}/raw/features.tsv.gz
            """

            def touch_filtered = solo_cell_filter != 'None'
                ? """
                mkdir -p ${prefix}.Solo.out/${feature}/filtered
                echo "" | gzip > ${prefix}.Solo.out/${feature}/filtered/matrix.mtx.gz
                echo "" | gzip > ${prefix}.Solo.out/${feature}/filtered/barcodes.tsv.gz
                echo "" | gzip > ${prefix}.Solo.out/${feature}/filtered/features.tsv.gz
            """
                : ''

            touch_raw + touch_filtered
        }
        .join('\n')

    def touch_summary = solo_features.contains('Gene')
        ? """
        touch ${prefix}.Solo.out/Gene/Summary.csv
    """
        : ''

    def touch_bam = args.contains('--outSAMtype') && args.contains('BAM')
        ? """
        ${args.contains('SortedByCoordinate') ? "touch ${prefix}.Aligned.sortedByCoord.out.bam" : ""}
        ${args.contains('Unsorted') ? "touch ${prefix}.Aligned.out.bam" : ""}
    """
        : ""
    def touch_sam = args =~ /--outSAMtype\s+(BAM|None)/ ? "" : "touch ${prefix}.Aligned.out.sam"
    def touch_transcriptome = args.contains('--quantMode') && args.contains('TranscriptomeSAM') ? "touch ${prefix}.Aligned.toTranscriptome.out.bam" : ""

    """
    mkdir -p ${prefix}.Solo.out
    ${touch_solo}
    touch ${prefix}.Log.final.out
    touch ${prefix}.Log.out
    touch ${prefix}.Log.progress.out
    ${touch_bam}
    ${touch_sam}
    ${touch_transcriptome}
    ${touch_summary}
    touch ${prefix}.SJ.out.tab
    """
}
