// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_SPLITSAMBYNUMBEROFREADS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        fasta: Path?,
        fai: Path?,
        arguments_file: Path?,
        split_to_N_reads: Integer?,
        split_to_N_files: Integer?,
        picard_splitsambynumberofreads_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: files("picardsplit/*.{bam,sam,cram}"),
    )

    script:
    def args = picard_splitsambynumberofreads_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--REFERENCE_SEQUENCE ${fasta}" : ""
    def args_file = arguments_file ? "--arguments_file ${arguments_file}" : ""
    if (!((!split_to_N_reads && split_to_N_files) || (split_to_N_reads && !split_to_N_files))) {
        error("You must provide either 'split_to_N_reads' or 'split_to_N_files', but not both.")
    }
    def split_arg = ''
    if (!split_to_N_reads) {
        split_arg = "--SPLIT_TO_N_FILES ${split_to_N_files}"
    }
    else {
        split_arg = "--SPLIT_TO_N_READS ${split_to_N_reads}"
    }
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard SplitSamByNumberOfReads] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """

    mkdir picardsplit

    picard \\
        -Xmx${avail_mem}M \\
        SplitSamByNumberOfReads \\
        ${split_arg} \\
        ${reference} \\
        ${args_file} \\
        ${args} \\
        --INPUT ${input} \\
        --OUTPUT picardsplit \\
        --OUT_PREFIX ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    if (!split_to_N_reads) {
        split_arg = "--SPLIT_TO_N_FILES ${split_to_N_files}"
    }
    else {
        split_arg = "--SPLIT_TO_N_READS ${split_to_N_reads}"
    }
    def ext = input.name.tokenize('.')[-1]
    if (!['bam', 'cram', 'sam'].contains(ext)) {
        ext = 'bam'
    }
    """
    mkdir picardsplit

    if echo "${split_to_N_files}" | grep -qE '^[1-9][0-9]*\$'; then
        i=1
        while [ \$i -le ${split_to_N_files} ]; do
            fname=\$(printf "%04d" \$i)
            touch picardsplit/${prefix}_\${fname}.${ext}
            i=\$((i + 1))
        done
    else
        touch picardsplit/${prefix}_0001.${ext}
    fi
    """
}
