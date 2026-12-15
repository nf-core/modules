// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        adapter_fasta: Path?,
        discard_trimmed_pass: Boolean,
        save_trimmed_fail: Boolean,
        save_merged: Boolean,
        fastp_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files('*.fastp.fastq.gz', optional: true),
        json: file('*.json'),
        html: file('*.html'),
        log: file('*.log'),
        reads_fail: files('*.fail.fastq.gz', optional: true),
        reads_merged: file('*.merged.fastq.gz', optional: true),
    )

    script:
    def args = fastp_args ?: ''
    def prefix = output_prefix ?: id
    def adapter_list = adapter_fasta ? "--adapter_fasta ${adapter_fasta}" : ""
    def fail_fastq = save_trimmed_fail && single_end ? "--failed_out ${prefix}.fail.fastq.gz" : save_trimmed_fail && !single_end ? "--failed_out ${prefix}.paired.fail.fastq.gz --unpaired1 ${prefix}_R1.fail.fastq.gz --unpaired2 ${prefix}_R2.fail.fastq.gz" : ''
    def out_fq1 = discard_trimmed_pass ? "${discard_trimmed_pass}" : (single_end ? "--out1 ${prefix}.fastp.fastq.gz" : "--out1 ${prefix}_R1.fastp.fastq.gz")
    def out_fq2 = discard_trimmed_pass ? "${discard_trimmed_pass}" : "--out2 ${prefix}_R2.fastp.fastq.gz"
    // fastp (1.3.6) --thread excludes its reader threads (and gzip if interleaved); keep >= 2 so workers do the gz compression
    def is_interleaved = fastp_args?.contains('--interleaved_in')
    def threads = Math.max(2, task.cpus - (is_interleaved || !single_end ? 2 : 1))
    // Added soft-links to original fastqs for consistent naming in MultiQC
    // Use single ended for interleaved. Add --interleaved_in in config.
    if (is_interleaved) {
        """
        [ ! -f  ${prefix}.fastq.gz ] && ln -sf ${reads.join(' ')} ${prefix}.fastq.gz

        fastp \\
            --stdout \\
            --in1 ${prefix}.fastq.gz \\
            --thread ${threads} \\
            --json ${prefix}.fastp.json \\
            --html ${prefix}.fastp.html \\
            ${adapter_list} \\
            ${fail_fastq} \\
            ${args} \\
            2>| >(tee ${prefix}.fastp.log >&2) \\
        | gzip -c > ${prefix}.fastp.fastq.gz
        """
    }
    else if (single_end) {
        """
        [ ! -f  ${prefix}.fastq.gz ] && ln -sf ${reads.join(' ')} ${prefix}.fastq.gz

        fastp \\
            --in1 ${prefix}.fastq.gz \\
            ${out_fq1} \\
            --thread ${threads} \\
            --json ${prefix}.fastp.json \\
            --html ${prefix}.fastp.html \\
            ${adapter_list} \\
            ${fail_fastq} \\
            ${args} \\
            2>| >(tee ${prefix}.fastp.log >&2)
        """
    }
    else {
        def merge_fastq = save_merged ? "-m --merged_out ${prefix}.merged.fastq.gz" : ''
        """
        [ ! -f  ${prefix}_R1.fastq.gz ] && ln -sf ${reads[0]} ${prefix}_R1.fastq.gz
        [ ! -f  ${prefix}_R2.fastq.gz ] && ln -sf ${reads[1]} ${prefix}_R2.fastq.gz
        fastp \\
            --in1 ${prefix}_R1.fastq.gz \\
            --in2 ${prefix}_R2.fastq.gz \\
            ${out_fq1} \\
            ${out_fq2} \\
            --json ${prefix}.fastp.json \\
            --html ${prefix}.fastp.html \\
            ${adapter_list} \\
            ${fail_fastq} \\
            ${merge_fastq} \\
            --thread ${threads} \\
            --detect_adapter_for_pe \\
            ${args} \\
            2>| >(tee ${prefix}.fastp.log >&2)
        """
    }

    stub:
    def prefix = output_prefix ?: id
    def is_single_output = fastp_args?.contains('--interleaved_in') || single_end
    def touch_reads = (discard_trimmed_pass) ? "" : (is_single_output) ? "echo '' | gzip > ${prefix}.fastp.fastq.gz" : "echo '' | gzip > ${prefix}_R1.fastp.fastq.gz ; echo '' | gzip > ${prefix}_R2.fastp.fastq.gz"
    def touch_merged = (!is_single_output && save_merged) ? "echo '' | gzip >  ${prefix}.merged.fastq.gz" : ""
    def touch_fail_fastq = (!save_trimmed_fail) ? "" : single_end ? "echo '' | gzip > ${prefix}.fail.fastq.gz" : "echo '' | gzip > ${prefix}.paired.fail.fastq.gz ; echo '' | gzip > ${prefix}_R1.fail.fastq.gz ; echo '' | gzip > ${prefix}_R2.fail.fastq.gz"
    """
    ${touch_reads}
    ${touch_fail_fastq}
    ${touch_merged}
    touch "${prefix}.fastp.json"
    touch "${prefix}.fastp.html"
    touch "${prefix}.fastp.log"
    """
}
