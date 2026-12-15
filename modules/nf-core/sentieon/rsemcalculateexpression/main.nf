// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_RSEMCALCULATEEXPRESSION {
    tag id
    label 'process_high'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        strandedness: String?,
        single_end: Boolean?,
        reads: List<Path>,
        index: Path,
        sentieon_rsemcalculateexpression_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        counts_gene: file("*.genes.results"),
        counts_transcript: file("*.isoforms.results"),
        stat: file("*.stat"),
        logs: file("*.log", optional: true),
        bam_star: file("*.STAR.genome.bam", optional: true),
        bam_genome: file("${prefix}.genome.bam", optional: true),
        bam_transcript: file("${prefix}.transcript.bam", optional: true),
    )

    script:
    def args = sentieon_rsemcalculateexpression_args ?: ''
    prefix = output_prefix ?: id

    def temporary_folder = args.contains('--temporary-folder') ? '' : ' --temporary-folder ./tmp/'

    def stranded = ''
    if (strandedness == 'forward') {
        stranded = '--strandedness forward'
    }
    else if (strandedness == 'reverse') {
        stranded = '--strandedness reverse'
    }

    // Detect if input is BAM file(s)
    def is_bam = reads.size() == 1 && reads[0].name.toLowerCase().endsWith('.bam')
    def alignment_mode = is_bam ? '--alignments' : ''

    // Use metadata for paired-end detection if available, otherwise empty (auto-detect)
    def paired_end = single_end == null ? "unknown" : (single_end ? "" : "--paired-end")

    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""

    """
    ${sentieonLicense}

    INDEX=`find -L ./ -name "*.grp" | sed 's/\\.grp\$//'`

    # Create symlink to sentieon in PATH
    ln -sf \$(which sentieon) ./STAR
    export PATH=".:\$PATH"

    # Use metadata-based paired-end detection, or auto-detect if no metadata provided
    PAIRED_END_FLAG="${paired_end}"
    if [ "${paired_end}" == "unknown" ]; then
        # Auto-detect only if no metadata provided
        if [ "${is_bam}" == "true" ]; then
            samtools flagstat ${reads.join(' ')} | grep -q 'paired in sequencing' && PAIRED_END_FLAG="--paired-end"
        else
            [ ${reads.size()} -gt 1 ] && PAIRED_END_FLAG="--paired-end"
        fi
    fi

    rsem-calculate-expression \\
        --num-threads ${task.cpus} \\
        ${alignment_mode} \\
        ${stranded} \\
        \$PAIRED_END_FLAG \\
        ${args}${temporary_folder} \\
        ${reads.join(' ')} \\
        \$INDEX \\
        ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    def is_bam = reads.size() == 1 && reads[0].name.toLowerCase().endsWith('.bam')
    """
    # Create symlink to sentieon in PATH for version detection
    ln -sf \$(which sentieon) ./STAR
    export PATH=".:\$PATH"

    touch ${prefix}.genes.results
    touch ${prefix}.isoforms.results
    touch ${prefix}.stat
    touch ${prefix}.log

    # Only create STAR BAM output when not in alignment mode
    if [ "${is_bam}" == "false" ]; then
        touch ${prefix}.STAR.genome.bam
    fi

    touch ${prefix}.genome.bam
    touch ${prefix}.transcript.bam
    """
}
