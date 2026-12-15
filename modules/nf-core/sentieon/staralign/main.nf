// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_STARALIGN {
    tag id
    label 'process_high'
    label 'sentieon'


    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        index: Path,
        gtf: Path,
        star_ignore_sjdbgtf: Boolean,
        sentieon_staralign_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs reads, 'input*/*'

    output:
    record(
        id: id,
        log_final: file('*Log.final.out'),
        log_out: file('*Log.out'),
        log_progress: file('*Log.progress.out'),
        bam: files('*d.out.bam', optional: true),
        bam_sorted: file("${prefix}.sortedByCoord.out.bam", optional: true),
        bam_sorted_aligned: file("${prefix}.Aligned.sortedByCoord.out.bam", optional: true),
        bam_transcript: file('*toTranscriptome.out.bam', optional: true),
        bam_unsorted: file('*Aligned.unsort.out.bam', optional: true),
        fastq: files('*fastq.gz', optional: true),
        tab: files('*.tab', optional: true),
        spl_junc_tab: file('*.SJ.out.tab', optional: true),
        read_per_gene_tab: file('*.ReadsPerGene.out.tab', optional: true),
        junction: file('*.out.junction', optional: true),
        sam: files('*.out.sam', optional: true),
        wig: files('*.wig', optional: true),
        bedgraph: files('*.bg', optional: true),
    )

    script:
    def args = sentieon_staralign_args ?: ''
    prefix = output_prefix ?: id
    def reads1 = single_end ? reads : (0..<reads.size()).findAll { ix -> ix % 2 == 0 }.collect { ix -> reads[ix] }.toList()
    def reads2 = single_end ? [] : (0..<reads.size()).findAll { ix -> ix % 2 == 1 }.collect { ix -> reads[ix] }.toList()
    def ignore_gtf = star_ignore_sjdbgtf ? '' : "--sjdbGTFfile ${gtf}"
    attrRG = args.contains("--outSAMattrRGline") ? "" : "--outSAMattrRGline 'ID:${prefix}' 'SM:${prefix}'"
    def out_sam_type = args.contains('--outSAMtype') ? '' : '--outSAMtype BAM Unsorted'
    mv_unsorted_bam = args.contains('--outSAMtype BAM Unsorted SortedByCoordinate') ? "mv ${prefix}.Aligned.out.bam ${prefix}.Aligned.unsort.out.bam" : ''

    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""
    """
    ${sentieonLicense}

    sentieon STAR \\
        --genomeDir ${index} \\
        --readFilesIn ${reads1.join(",")} ${reads2.join(",")} \\
        --runThreadN ${task.cpus} \\
        --outFileNamePrefix ${prefix}. \\
        ${out_sam_type} \\
        ${ignore_gtf} \\
        ${attrRG} \\
        ${args}

    ${mv_unsorted_bam}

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
    """
    echo "" | gzip > ${prefix}.unmapped_1.fastq.gz
    echo "" | gzip > ${prefix}.unmapped_2.fastq.gz
    touch ${prefix}Xd.out.bam
    touch ${prefix}.Log.final.out
    touch ${prefix}.Log.out
    touch ${prefix}.Log.progress.out
    touch ${prefix}.sortedByCoord.out.bam
    touch ${prefix}.toTranscriptome.out.bam
    touch ${prefix}.Aligned.unsort.out.bam
    touch ${prefix}.Aligned.sortedByCoord.out.bam
    touch ${prefix}.tab
    touch ${prefix}.SJ.out.tab
    touch ${prefix}.ReadsPerGene.out.tab
    touch ${prefix}.Chimeric.out.junction
    touch ${prefix}.out.sam
    touch ${prefix}.Signal.UniqueMultiple.str1.out.wig
    touch ${prefix}.Signal.UniqueMultiple.str1.out.bg
    """
}
