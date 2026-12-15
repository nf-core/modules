// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARABRICKS_RNAFQ2BAM {
    tag id
    label 'process_high'
    label 'process_gpu'

    container "nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        fasta: Path,
        index: Path,
        qc_metrics: Boolean,
        mark_duplicates: Boolean,
        parabricks_rnafq2bam_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        log_final: file("${prefix}.Log.final.out"),
        log_out: file("${prefix}.Log.out"),
        log_progress: file("${prefix}.Log.progress.out"),
        bam: file("${prefix}.bam", optional: true),
        bai: file("${prefix}.bam.bai", optional: true),
        bam_sorted: files("*.sortedByCoord.out.bam", optional: true),
        bam_sorted_aligned: file("*.Aligned.sortedByCoord.out.bam", optional: true),
        bam_transcript: file("*toTranscriptome.out.bam", optional: true),
        bam_unsorted: file("*Aligned.unsort.out.bam", optional: true),
        fastq: files("*fastq.gz", optional: true),
        tab: files("*.tab", optional: true),
        spl_junc_tab: file("*.SJ.out.tab", optional: true),
        read_per_gene_tab: file("*.ReadsPerGene.out.tab", optional: true),
        junction: file("*.out.junction", optional: true),
        sam: files("*.out.sam", optional: true),
        wig: files("*.wig", optional: true),
        bedgraph: files("*.bg", optional: true),
        qc_metrics: file("${prefix}_qc_metrics", type: 'dir', optional: true),
        duplicate_metrics: file("${prefix}.duplicate-metrics.txt", optional: true),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> ['conda', 'mamba'].contains(p) }.size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = parabricks_rnafq2bam_args ?: ''
    prefix = output_prefix ?: id

    def fastqs = reads
    if (!single_end && fastqs.size() % 2 != 0) {
        error("Paired-end input for ${id} needs an even number of FASTQ files ordered R1, R2 per pair; got ${fastqs.size()}.")
    }
    def in_fq_command = single_end
        ? fastqs.collect { fq -> "--in-se-fq ${fq}" }.join(' ')
        : fastqs.collate(2).collect { pair -> "--in-fq ${pair.join(' ')}" }.join(' ')
    def num_gpus = task.accelerator ? "--num-gpus ${task.accelerator.request}" : ''

    def qc_metrics_command = qc_metrics ? "--out-qc-metrics-dir ${prefix}_qc_metrics" : ""
    def duplicate_metrics_command = mark_duplicates ? "--out-duplicate-metrics ${prefix}.duplicate-metrics.txt" : "--no-markdups"

    """
    pbrun \\
        rna_fq2bam  \\
        --ref ${fasta} \\
        ${in_fq_command} \\
        --output-dir . \\
        --genome-lib-dir ${index} \\
        --out-bam ${prefix}.bam \\
        --logfile ${prefix}.pbrun.log \\
        --out-prefix ${prefix}. \\
        ${num_gpus} \\
        ${qc_metrics_command} \\
        ${duplicate_metrics_command} \\
        --preserve-file-symlinks \\
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> ['conda', 'mamba'].contains(p) }.size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    prefix = output_prefix ?: id
    def qc_metrics_output = qc_metrics ? "mkdir ${prefix}_qc_metrics" : ""
    def duplicate_metrics_output = mark_duplicates ? "touch ${prefix}.duplicate-metrics.txt" : ""
    """
    echo "" | gzip > ${prefix}.unmapped_1.fastq.gz
    echo "" | gzip > ${prefix}.unmapped_2.fastq.gz
    touch ${prefix}.bam
    touch ${prefix}.bam.bai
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
    ${qc_metrics_output}
    ${duplicate_metrics_output}
    """
}
