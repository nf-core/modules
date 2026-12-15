// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MITOHIFI_MITOHIFI {
    tag id
    label 'process_high'

    // Docker image available at the project github repository
    container 'ghcr.io/marcelauliano/mitohifi:3.2.3'

    input:
    record(
        id: String,
        input: List<Path>,
        ref_fa: Path,
        ref_gb: Path,
        input_mode: String,
        mito_code: Integer,
        mitohifi_mitohifi_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("final_mitogenome.fasta"),
        stats: file("contigs_stats.tsv"),
        gb: file("final_mitogenome.gb", optional: true),
        gff: file("final_mitogenome.gff", optional: true),
        all_potential_contigs: file("all_potential_contigs.fa", optional: true),
        contigs_annotations: file("contigs_annotations.png", optional: true),
        contigs_circularization: file("contigs_circularization/", type: 'dir', optional: true),
        contigs_filtering: file("contigs_filtering/", type: 'dir', optional: true),
        coverage_mapping: file("coverage_mapping/", type: 'dir', optional: true),
        coverage_plot: file("coverage_plot.png", optional: true),
        final_mitogenome_annotation: file("final_mitogenome.annotation.png", optional: true),
        final_mitogenome_choice: file("final_mitogenome_choice/", type: 'dir', optional: true),
        final_mitogenome_coverage: file("final_mitogenome.coverage.png", optional: true),
        potential_contigs: file("potential_contigs/", type: 'dir', optional: true),
        reads_mapping_and_assembly: file("reads_mapping_and_assembly/", type: 'dir', optional: true),
        shared_genes: file("shared_genes.tsv", optional: true),
        log: file("*.log"),
        all_files: files("*"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("Error: MitoHiFi module does not support Conda. Please use Docker / Singularity instead.")
    }

    // Check input compression
    def isGzipped = input.collect { f -> f.extension == "gz" }
    if (isGzipped.any { g -> g } && input_mode == "contigs") {
        error("Error: Running Mitohifi in contigs mode requires uncompressed input!")
    }
    if (isGzipped.any { g -> g } && !isGzipped.every { g -> g }) {
        error("Error: MitoHiFi requires all inputs to either be uncompressed or compressed!")
    }

    // Set up the input mode argument
    def modeMap = [contigs: '-c', reads: '-r']
    if (!modeMap.containsKey(input_mode)) {
        error("Error: invalid MitoHiFi input mode: ${input_mode}. Must be either 'contigs' or 'reads'!")
    }
    def input_mode_arg = modeMap[input_mode]

    // Concatenate inputs together if more than one. We have to do this via a call to
    // cat as using process substitution doesn't work as the inputs are passed to
    // other subshells
    def temp_ext = isGzipped.every { g -> g } ? "fa.gz" : "fa"
    def concatenate_command = input.size() > 1 ? "cat ${input.join(' ')} > temp_input.${temp_ext}" : ""
    def input_string = input.size() > 1 ? "temp_input.${temp_ext}" : input.join(' ')
    def cleanup = input.size() > 1 ? "rm temp_input.${temp_ext}" : ""

    def args = mitohifi_mitohifi_args ?: ''
    def prefix = output_prefix ?: id
    """
    ${concatenate_command}

    mitohifi.py \\
        ${input_mode_arg} ${input_string} \\
        -f ${ref_fa} \\
        -g ${ref_gb} \\
        -o ${mito_code} \\
        -t ${task.cpus} \\
        ${args} \\
        | tee ${prefix}.log

    ${cleanup}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch final_mitogenome.fasta
    touch final_mitogenome.gb
    touch final_mitogenome.gff
    touch contigs_stats.tsv
    touch all_potential_contigs.fa
    touch contigs_annotations.png
    touch coverage_plot.png
    touch final_mitogenome.annotation.png
    touch final_mitogenome.coverage.png
    touch shared_genes.tsv
    touch shared_genes.tsv
    touch ${prefix}.log

    mkdir contigs_circularization
    mkdir contigs_filtering
    mkdir coverage_mapping
    mkdir final_mitogenome_choice
    mkdir potential_contigs
    mkdir reads_mapping_and_assembly
    """
}
