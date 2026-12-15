// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RASTAIR2_MBIAS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path,
        index: Path,
        fasta: Path,
        fai: Path,
        rastair2_mbias_args: String?,
        rastair2_mbias_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file("*.mbias.html"),
        cutoffs: files("*.cutoffs.txt", optional: true),
    )

    script:
    def args = rastair2_mbias_args ?: ''
    def args2 = rastair2_mbias_args2 ?: ''
    def prefix = output_prefix ?: id
    // The report tells read 1 from read 2 and OT from OB with read-pair flags, so it needs paired-end reads.
    if (single_end) {
        error("rastair2 mbias needs paired-end reads: it assigns strands and read ends from read-pair flags")
    }
    // `rastair mbias --bam` resolves symlinks and misses the staged .bai/.fai, so per-read runs here
    """
    rastair per-read \\
        ${args} \\
        --threads ${task.cpus} \\
        --fasta-file ${fasta} \\
        --bed ${prefix}.per_read.bed.gz \\
        ${bam}

    # The report fails on an empty table, so reads without CpGs mean no estimate rather than an error
    reads_with_cpgs=\$(gzip -dc ${prefix}.per_read.bed.gz | awk -F '\\t' '!/^#/ && \$10 > 0 { n++ } END { print n + 0 }')
    if [ "\$reads_with_cpgs" -gt 0 ]; then
        # rastair looks for its R scripts next to the binary, but conda installs them under share/
        rastair mbias \\
            ${args2} \\
            --r-script-dir \$(dirname \$(which rastair))/../share/rastair/scripts \\
            --no-vbias \\
            --no-gc \\
            --threads ${task.cpus} \\
            --bed ${prefix}.per_read.bed.gz \\
            --output-prefix .
        mv qc_report.html ${prefix}.mbias.html
    else
        echo "<html><body><p>${prefix}: no reads with CpGs in range, so no M-bias estimate.</p></body></html>" > ${prefix}.mbias.html
    fi

    rm ${prefix}.per_read.bed.gz ${prefix}.per_read.bed.gz.tbi
    for cutoffs in *_cutoffs.txt; do
        [ -e "\$cutoffs" ] || continue
        mv "\$cutoffs" "${prefix}.\${cutoffs%_cutoffs.txt}.cutoffs.txt"
    done
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.mbias.html
    touch ${prefix}.chr1.cutoffs.txt
    """
}
