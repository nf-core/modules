// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FAQCS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        faqcs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files('*.trimmed.fastq.gz', optional: true),
        stats: file('*.stats.txt', optional: true),
        debug: file('debug', type: 'dir', optional: true),
        statspdf: file('*_qc_report.pdf', optional: true),
        reads_fail: file('*.discard.fastq.gz', optional: true),
        reads_unpaired: file('*.trimmed.unpaired.fastq.gz', optional: true),
        log: file('*.log')
    )

    script:
    def args = faqcs_args ?: ''
    // Added soft-links to original fastqs for consistent naming in MultiQC
    def prefix = output_prefix ?: id
    if (single_end) {
        """
        [ ! -f  ${prefix}.fastq.gz ] && ln -s ${reads.join(' ')} ${prefix}.fastq.gz
        FaQCs \\
            -d . \\
            -u ${prefix}.fastq.gz \\
            --prefix ${prefix} \\
            -t ${task.cpus} \\
            ${args} \\
            2>| >(tee ${prefix}.log >&2)


        if [[ -f ${prefix}.unpaired.trimmed.fastq ]]; then
            mv ${prefix}.unpaired.trimmed.fastq ${prefix}.trimmed.fastq
            gzip ${prefix}.trimmed.fastq
        fi
        if [[ -f ${prefix}.discard.trimmed.fastq ]]; then
            mv ${prefix}.discard.trimmed.fastq ${prefix}.trimmed.discard.fastq
            gzip ${prefix}.trimmed.discard.fastq
        fi

        # Debug: collect all debug files in one directory (--debug)
        if [[ -f ${prefix}.base.matrix ]]; then
            mkdir debug
            mv *.{base,for_qual_histogram,length_count,quality}*.* debug
        fi
        """
    } else {
        """
        [ ! -f  ${prefix}_1.fastq.gz ] && ln -s ${reads[0]} ${prefix}_1.fastq.gz
        [ ! -f  ${prefix}_2.fastq.gz ] && ln -s ${reads[1]} ${prefix}_2.fastq.gz
        FaQCs \\
            -d . \\
            -1 ${prefix}_1.fastq.gz \\
            -2 ${prefix}_2.fastq.gz \\
            --prefix ${id} \\
            -t ${task.cpus} \\
            ${args} \\
            2>| >(tee ${prefix}.log >&2)

        # Unpaired
        if [[ -f ${prefix}.unpaired.trimmed.fastq ]]; then
            # If it is empty remove it
            if [[ ! -s ${prefix}.unpaired.trimmed.fastq ]]; then
                rm ${prefix}.unpaired.trimmed.fastq
            else
                mv ${prefix}.unpaired.trimmed.fastq ${prefix}.trimmed.unpaired.fastq
                gzip ${prefix}.trimmed.unpaired.fastq
            fi
        fi

        # R1
        if [[ -f ${prefix}.1.trimmed.fastq ]]; then
            mv ${prefix}.1.trimmed.fastq ${prefix}_1.trimmed.fastq
            gzip ${prefix}_1.trimmed.fastq
        fi

        # R2
        if [[ -f ${prefix}.2.trimmed.fastq ]]; then
            mv ${prefix}.2.trimmed.fastq ${prefix}_2.trimmed.fastq
            gzip ${prefix}_2.trimmed.fastq
        fi

        # Discarded: Created if --discard argument is passed
        if [[ -f ${prefix}.discard.trimmed.fastq ]]; then
            mv ${prefix}.discard.trimmed.fastq ${prefix}.trimmed.discard.fastq
            gzip ${prefix}.trimmed.discard.fastq
        fi

        # Debug: collect all debug files in one directory (--debug)
        if [[ -f ${prefix}.base.matrix ]]; then
            mkdir debug
            mv *.{base,for_qual_histogram,length_count,quality}*.* debug
        fi
        """
    }

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.trimmed.fastq.gz
    touch ${prefix}.stats.txt
    touch ${prefix}_qc_report.pdf
    touch ${prefix}.log
    echo "" | gzip > ${prefix}.discard.fastq.gz
    echo "" | gzip > ${prefix}.trimmed.unpaired.fastq.gz
    mkdir debug
    touch debug/${prefix}.for_qual_histogram.txt
    """
}
