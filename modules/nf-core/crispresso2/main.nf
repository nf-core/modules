// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CRISPRESSO2 {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        amplicon_file: Path?,
        amplicon_sequences: String?,
        crispresso2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: files("CRISPResso_on_*"),
        html: files("*.html"),
        txt: files("CRISPResso_on_*/*.txt"),
    )

    script:
    def args = crispresso2_args ?: ''
    def prefix = output_prefix ?: id

    // Handle single-end vs paired-end reads
    def read_inputs = ""
    if (reads.size() == 1) {
        read_inputs = "-r1 ${reads.join(' ')}"
    }
    else {
        read_inputs = "-r1 ${reads[0]} -r2 ${reads[1]}"
    }

    // Handle amplicon sequence vs amplicon file
    def amplicon_input = ""
    if (amplicon_file && amplicon_sequences) {
        error("Both amplicon_file and amplicon_sequences are provided. Please provide only one.")
    }
    else if (amplicon_file) {
        amplicon_input = "-a \"\$(paste -sd, ${amplicon_file})\""
    }
    else if (amplicon_sequences) {
        amplicon_input = "-a ${amplicon_sequences}"
    }
    else if (crispresso2_args && !crispresso2_args.contains("--auto")) {
        error("Neither amplicon_file nor amplicon_sequences is provided and automatic amplicon detection is not enabled. Please provide one.")
    }

    """
    export MPLCONFIGDIR=.matplotlib
    CRISPResso \\
        ${read_inputs} \\
        ${amplicon_input} \\
        --name ${prefix} \\
        --output_folder . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    set -e
    export MPLCONFIGDIR=.matplotlib

    mkdir -p CRISPResso_on_${prefix}
    touch CRISPResso_on_${prefix}/${prefix}.html
    touch CRISPResso_on_${prefix}/CRISPResso_report.html
    touch CRISPResso_on_${prefix}/CRISPResso_mapping_statistics.txt
    touch CRISPResso_on_${prefix}/quantification_of_editing_frequency.txt
    touch ${prefix}.html
    """
}
