// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KRAKENUNIQ_PRELOADEDKRAKENUNIQ {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        sequences: List<Path>,
        prefixes: List<String>,
        sequence_type: String,
        db: Path,
        save_output_reads: Boolean,
        report_file: Boolean,
        save_output: Boolean,
        krakenuniq_preloadedkrakenuniq_args: String?,
        krakenuniq_preloadedkrakenuniq_args2: String?
    )

    stage:

    // We stage sequencing files in a sub-directory so we don't accidentally gzip them later.
    stageAs sequences, 'sequences/*'

    output:
    record(
        id: id,
        classified_reads: files("*.classified.${sequence_type}.gz", optional: true),
        unclassified_reads: files("*.unclassified.${sequence_type}.gz", optional: true),
        classified_assignment: files('*.krakenuniq.classified.txt', optional: true),
        report: files('*.krakenuniq.report.txt', optional: true),
    )

    script:
    if (sequence_type !in ['fasta', 'fastq']) {
        error("sequence_type must be 'fasta' or 'fastq'")
    }

    def args = krakenuniq_preloadedkrakenuniq_args ?: ''
    def args2 = krakenuniq_preloadedkrakenuniq_args2 ?: ''
    def preload_mode = !args2.contains('--preload-size')
    def preload_cmd = preload_mode ? "krakenuniq ${args} --db ${db} --preload --threads ${task.cpus}" : ''

    def classified = single_end ? "\${PREFIX}.classified.${sequence_type}" : "\${PREFIX}.merged.classified.${sequence_type}"
    def unclassified = single_end ? "\${PREFIX}.unclassified.${sequence_type}" : "\${PREFIX}.merged.unclassified.${sequence_type}"
    def classified_option = save_output_reads ? "--classified-out \"${classified}\"" : ''
    def unclassified_option = save_output_reads ? "--unclassified-out \"${unclassified}\"" : ''
    def output_option = save_output ? '--output "\${PREFIX}.krakenuniq.classified.txt"' : ''
    def report = report_file ? '--report-file "\${PREFIX}.krakenuniq.report.txt"' : ''
    def compress_reads_command = save_output_reads ? "find . -maxdepth 0 -name '*.${sequence_type}' -print0 | xargs -0 -t -P ${task.cpus} -I % gzip --no-name %" : ''
    def command_inputs_file = '.inputs.txt'


    if (single_end) {
        if (sequences.size() != prefixes.size()) {
            error("sequences.size() == prefixes.size() failed")
        }
        def command_inputs = (0..<prefixes.size()).collect { i -> "${sequences[i]}\t${prefixes[i]}" }.toList()

        """
        # Store the batch of samples for later command input.
        cat <<-END_INPUTS > ${command_inputs_file}
        ${command_inputs.join('\n        ')}
        END_INPUTS

        ${preload_cmd}

        # Run the KrakenUniq classification on each sample in the batch.
        while IFS='\t' read -r SEQ PREFIX; do
            krakenuniq \\
                --db ${db} \\
                --threads ${task.cpus} \\
                ${report} \\
                ${output_option} \\
                ${unclassified_option} \\
                ${classified_option} \\
                ${args2} \\
                "\${SEQ}"
        done < ${command_inputs_file}

        ${compress_reads_command}
        """
    }
    else {
        if (sequences.size() != prefixes.size() * 2) {
            error("sequences.size() / 2 == prefixes.size() failed")
        }
        def command_inputs = (0..<prefixes.size()).collect { i -> "${sequences[2 * i]}\t${sequences[2 * i + 1]}\t${prefixes[i]}" }.toList()

        """
        # Store the batch of samples for later command input.
        cat <<-END_INPUTS > ${command_inputs_file}
        ${command_inputs.join('\n        ')}
        END_INPUTS

        ${preload_cmd}

        # Run the KrakenUniq classification on each sample in the batch.
        while IFS='\t' read -r FIRST_SEQ SECOND_SEQ PREFIX; do
            krakenuniq \\
                --db ${db} \\
                --threads ${task.cpus} \\
                ${report} \\
                ${output_option} \\
                ${unclassified_option} \\
                ${classified_option} \\
                --paired \\
                ${args2} \\
                "\${FIRST_SEQ}" "\${SECOND_SEQ}"
        done < ${command_inputs_file}

        ${compress_reads_command}
        """
    }

    stub:
    if (sequence_type !in ['fasta', 'fastq']) {
        error("sequence_type must be 'fasta' or 'fastq'")
    }
    def expected_sequences = single_end ? prefixes.size() : prefixes.size() * 2
    if (sequences.size() != expected_sequences) {
        error("(single_end ? sequences.size() : sequences.size() / 2) == prefixes.size() failed")
    }

    def merged_suffix = single_end ? '' : '.merged'
    def prefix_list = prefixes.collect { item -> "'${item}'" }.join(' ')

    """
    for PREFIX in ${prefix_list}; do
        echo '<3 nf-core' > "\${PREFIX}.krakenuniq.classified.txt"
        echo '<3 nf-core' > "\${PREFIX}.krakenuniq.report.txt"
        echo '<3 nf-core' | gzip -n > "\${PREFIX}${merged_suffix}.classified.${sequence_type}.gz"
        echo '<3 nf-core' | gzip -n > "\${PREFIX}${merged_suffix}.unclassified.${sequence_type}.gz"
    done
    """
}
