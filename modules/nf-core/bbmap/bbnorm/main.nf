// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BBMAP_BBNORM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        fastq: List<Path>,
        extra: List<Path>?,
        save_tossed: Boolean,
        save_hist: Boolean,
        save_histout: Boolean,
        save_peaks: Boolean,
        save_depth_bins: Boolean,
        bbmap_bbnorm_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("${prefix}*.nm.fastq.gz"),
        log: file("${prefix}.bbnorm.log"),
        tossed_reads: files("${prefix}*.tossed.fastq.gz", optional: true),
        hist: file("${prefix}.hist.txt", optional: true),
        histout: file("${prefix}.histout.txt", optional: true),
        peaks: file("${prefix}.peaks.txt", optional: true),
        fastq_lowdepth: file("${prefix}.lowdepth.fastq.gz", optional: true),
        fastq_middepth: file("${prefix}.middepth.fastq.gz", optional: true),
        fastq_highdepth: file("${prefix}.highdepth.fastq.gz", optional: true),
    )

    script:
    def args = bbmap_bbnorm_args ?: ''
    prefix = output_prefix ?: id
    def reads_out = single_end
        ? ["${prefix}.nm.fastq.gz"]
        : ["${prefix}_1.nm.fastq.gz", "${prefix}_2.nm.fastq.gz"]
    def tossed_out = single_end
        ? ["${prefix}.tossed.fastq.gz"]
        : ["${prefix}_1.tossed.fastq.gz", "${prefix}_2.tossed.fastq.gz"]

    def input_cmd = single_end ? "in=\"${fastq.collect { reads_file -> reads_file.name }.join(',')}\"" : "in=\"${fastq[0].name}\" in2=\"${fastq[1].name}\""
    def output_cmd = single_end ? "out=\"${reads_out[0]}\"" : "out1=\"${reads_out[0]}\" out2=\"${reads_out[1]}\""
    def tossed = !save_tossed ? '' : single_end ? "outt=\"${tossed_out[0]}\"" : "outt=\"${tossed_out[0]}\" outt2=\"${tossed_out[1]}\""
    def hist = save_hist ? "hist=\"${prefix}.hist.txt\"" : ''
    def histout = save_histout ? "histout=\"${prefix}.histout.txt\"" : ''
    def peaks = save_peaks ? "peaks=\"${prefix}.peaks.txt\"" : ''
    def depth_bins = save_depth_bins ? "outlow=\"${prefix}.lowdepth.fastq.gz\" outmid=\"${prefix}.middepth.fastq.gz\" outhigh=\"${prefix}.highdepth.fastq.gz\"" : ''
    def extra_reads = extra ? "extra=\"${extra.collect { extra_file -> extra_file.name }.join(',')}\"" : ''

    def memory = '-Xmx3g'
    if (!task.memory) {
        log.info('[BBNorm]: Available memory not known, defaulting to 3 GB. Specify process memory requirements to change this.')
    }
    else {
        def memory_gb = (task.memory.toGiga() * 95).intdiv(100)
        memory = "-Xmx${memory_gb > 1 ? memory_gb : 1}g"
    }

    // Nextflow forwards the host's \$TMPDIR into Singularity/Apptainer containers without
    // bind-mounting it, so multipass temp files must stay under the task's own (bound) work dir.
    """
    mkdir -p tmp

    bbnorm.sh \\
        ${input_cmd} \\
        ${output_cmd} \\
        ${extra_reads} \\
        ${tossed} \\
        ${hist} \\
        ${histout} \\
        ${peaks} \\
        ${depth_bins} \\
        tmpdir=tmp \\
        ${args} \\
        threads=${task.cpus} \\
        ${memory} \\
        &> "${prefix}.bbnorm.log"

    rm -rf tmp
    """

    stub:
    def args = bbmap_bbnorm_args ?: ''
    prefix = output_prefix ?: id
    def reads_out = single_end
        ? ["${prefix}.nm.fastq.gz"]
        : ["${prefix}_1.nm.fastq.gz", "${prefix}_2.nm.fastq.gz"]
    def tossed_out = single_end
        ? ["${prefix}.tossed.fastq.gz"]
        : ["${prefix}_1.tossed.fastq.gz", "${prefix}_2.tossed.fastq.gz"]
    def touch_reads = reads_out.collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n')
    def touch_tossed = save_tossed ? tossed_out.collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n') : ''
    def touch_hist = save_hist ? "touch \"${prefix}.hist.txt\"" : ''
    def touch_histout = save_histout ? "touch \"${prefix}.histout.txt\"" : ''
    def touch_peaks = save_peaks ? "touch \"${prefix}.peaks.txt\"" : ''
    def touch_depth_bins = save_depth_bins ? ["lowdepth", "middepth", "highdepth"].collect { bin -> "echo '' | gzip > \"${prefix}.${bin}.fastq.gz\"" }.join('\n') : ''
    """
    echo "${args}"

    touch "${prefix}.bbnorm.log"
    ${touch_reads}
    ${touch_tossed}
    ${touch_hist}
    ${touch_histout}
    ${touch_peaks}
    ${touch_depth_bins}
    """
}
