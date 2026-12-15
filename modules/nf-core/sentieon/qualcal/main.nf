// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_QUALCAL {
    tag id
    label 'process_medium'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        input_index: List<Path>,
        fasta: Path,
        fai: Path,
        known_sites: List<Path>?,
        known_sites_tbi: List<Path>?,
        recalibration_table: Path?,
        generate_recalibrated_bams: Boolean,
        sentieon_qualcal_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        table: file("*.table", optional: true),
        table_post: file("*.table.post", optional: true),
        recal_alignment: file("*.{cram,bam}", optional: true),
        csv: file("*.csv", optional: true),
        pdf: file("*.pdf", optional: true),
    )

    script:
    def args = sentieon_qualcal_args ?: ''
    def prefix = output_prefix ?: id
    def input_list = input.collect { in -> "-i ${in}" }.join(' ')
    def knownSites = known_sites ? known_sites.collect { in -> "-k ${in}" }.join(' ') : ""
    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""

    // Create recalibration table. Actual base quality recalibration can be done during Variant calling with Sentieon
    if (!recalibration_table) {
        """
        ${sentieonLicense}

        sentieon driver \\
            -t ${task.cpus} \\
            -r ${fasta} \\
            ${input_list} \\
            --algo QualCal \\
            ${args} \\
            ${knownSites} \\
            ${prefix}.table
        """
    }
    else {
        // Runs basequality recalibration with a previous generated table
        if (input.size() != 1) {
            error("SENTIEON_QUALCAL: recalibration needs exactly one input file (upstream fails on input.name.endsWith otherwise)")
        }
        def file_suffix = input[0].name.endsWith(".bam") ? "bam" : "cram"
        def recalibrated_bam = generate_recalibrated_bams ? "--algo ReadWriter ${prefix}.recalibrated.${file_suffix}" : ""
        """
        ${sentieonLicense}

        sentieon driver \\
            -t ${task.cpus} \\
            -r ${fasta} \\
            -i ${input.join(' ')} \\
            -q ${recalibration_table} \\
            --algo QualCal \\
            ${args} \\
            ${knownSites} \\
            ${prefix}.table.post \\
            ${recalibrated_bam} \\

        sentieon driver \\
            -t ${task.cpus} \\
            --algo QualCal \\
            --plot \\
            --before ${prefix}.table \\
            --after ${prefix}.table.post \\
            ${args} \\
            ${prefix}.csv

        sentieon plot QualCal -o ${prefix}.pdf ${prefix}.csv
        """
    }

    stub:
    def prefix = output_prefix ?: id
    if (input.size() != 1) {
        error("SENTIEON_QUALCAL: the stub needs exactly one input file (upstream fails on input.name.endsWith otherwise)")
    }
    def file_suffix = input[0].name.endsWith(".bam") ? "bam" : "cram"
    def recalibrated_bam = generate_recalibrated_bams ? "${prefix}.recalibrated.${file_suffix}" : ""
    def recalibrated_bam_cmd = generate_recalibrated_bams ? "touch ${recalibrated_bam}" : ""
    """
    touch ${prefix}.table
    touch ${prefix}.table.post
    ${recalibrated_bam_cmd}
    touch ${prefix}.csv
    touch ${prefix}.pdf
    """
}
