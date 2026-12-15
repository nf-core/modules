// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRIMGALORE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        trimgalore_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files("*{3prime,5prime,trimmed,val}{,_1,_2}.fq.gz"),
        log: files("*report.txt", optional: true),
        json: files("*report.json", optional: true),
        unpaired: files("*unpaired{,_1,_2}.fq.gz", optional: true),
        html: files("*.html", optional: true),
        zip: files("*.zip", optional: true),
    )

    script:
    def args = trimgalore_args ?: ''
    // Calculate number of --cores for TrimGalore based on value of task.cpus
    // See: https://github.com/FelixKrueger/TrimGalore/blob/master/CHANGELOG.md#version-060-release-on-1-mar-2019
    // See: https://github.com/nf-core/atacseq/pull/65
    def cores = 1
    if (task.cpus) {
        cores = task.cpus - 4
        if (single_end) {
            cores = task.cpus - 3
        }
        if (cores < 1) {
            cores = 1
        }
        if (cores > 8) {
            cores = 8
        }
    }

    // Added soft-links to original fastqs for consistent naming in MultiQC
    def prefix = output_prefix ?: id
    if (single_end) {
        // String.split and List.removeAll are not in the typed stdlib: mark each split point,
        // tokenize on the marker, and keep the args that do not mention R2
        def args_list = args
            .replaceAll("\\s(?=--)", "\u0000")
            .tokenize("\u0000")
            .findAll { arg -> !arg.toLowerCase().contains('_r2 ') }
        """
        [ ! -f  ${prefix}.fastq.gz ] && ln -s ${reads.join(' ')} ${prefix}.fastq.gz
        trim_galore \\
            ${args_list.join(' ')} \\
            --cores ${cores} \\
            --gzip \\
            ${prefix}.fastq.gz
        """
    }
    else {
        """
        [ ! -f  ${prefix}_1.fastq.gz ] && ln -s ${reads[0]} ${prefix}_1.fastq.gz
        [ ! -f  ${prefix}_2.fastq.gz ] && ln -s ${reads[1]} ${prefix}_2.fastq.gz
        trim_galore \\
            ${args} \\
            --cores ${cores} \\
            --paired \\
            --gzip \\
            ${prefix}_1.fastq.gz \\
            ${prefix}_2.fastq.gz
        """
    }

    stub:
    def prefix = output_prefix ?: id
    def output_command = ""
    if (single_end) {
        output_command = "echo '' | gzip > ${prefix}_trimmed.fq.gz ;"
        output_command += "touch ${prefix}.fastq.gz_trimming_report.txt ;"
        output_command += "touch ${prefix}.fastq.gz_trimming_report.json"
    }
    else {
        output_command = "echo '' | gzip > ${prefix}_1_trimmed.fq.gz ;"
        output_command += "touch ${prefix}_1.fastq.gz_trimming_report.txt ;"
        output_command += "touch ${prefix}_1.fastq.gz_trimming_report.json ;"
        output_command += "echo '' | gzip > ${prefix}_2_trimmed.fq.gz ;"
        output_command += "touch ${prefix}_2.fastq.gz_trimming_report.txt ;"
        output_command += "touch ${prefix}_2.fastq.gz_trimming_report.json"
    }
    """
    ${output_command}
    """
}
