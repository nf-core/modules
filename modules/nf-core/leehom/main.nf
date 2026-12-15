// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LEEHOM {
    tag id
    label 'process_low'

    // WARN: Version information not provided by tool on CLI. Please update version string below when bumping container versions.
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        leehom_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam", optional: true),
        fq_pass: file("${prefix}.fq.gz", optional: true),
        fq_fail: file("${prefix}.fail.fq.gz", optional: true),
        unmerged_r1_fq_pass: file("${prefix}_r1.fq.gz", optional: true),
        unmerged_r1_fq_fail: file("${prefix}_r1.fail.fq.gz", optional: true),
        unmerged_r2_fq_pass: file("${prefix}_r2.fq.gz", optional: true),
        unmerged_r2_fq_fail: file("${prefix}_r2.fail.fq.gz", optional: true),
        log: file("*.log"),
    )

    script:
    def args = leehom_args ?: ''
    prefix = output_prefix ?: id
    if (reads[0].name.endsWith('.bam')) {
        """
        leeHom \\
            ${args} \\
            -t ${task.cpus} \\
            -o ${prefix}.bam \\
            --log ${prefix}.log \\
            ${reads.join(' ')}
        """
    }
    else if (single_end) {
        """
        leeHom \\
            ${args} \\
            -t ${task.cpus} \\
            -fq1 ${reads.join(' ')} \\
            -fqo ${prefix} \\
            --log ${prefix}.log
        """
    }
    else {
        """
        leeHom \\
            ${args} \\
            -t ${task.cpus} \\
            -fq1 ${reads[0]} \\
            -fq2 ${reads[1]} \\
            -fqo ${prefix} \\
            --log ${prefix}.log
        """
    }

    stub:
    prefix = output_prefix ?: id
    is_bam = reads[0].name.endsWith('.bam')
    is_single_end = single_end

    """
    if [[ "${is_bam}" == "true" ]]; then
        touch ${prefix}.bam
    else
        echo "" | gzip > ${prefix}.fq.gz
        echo "" | gzip > ${prefix}.fail.fq.gz
        if [[ "${is_single_end}" == "false" ]]; then
            echo "" | gzip > ${prefix}_r1.fq.gz
            echo "" | gzip > ${prefix}_r1.fail.fq.gz
            echo "" | gzip > ${prefix}_r2.fq.gz
            echo "" | gzip > ${prefix}_r2.fail.fq.gz
        fi
    fi
    touch ${prefix}.log
    """
}
