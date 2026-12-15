// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HIFITRIMMER_TRIM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        bed: Path,
        hifitrimmer_trim_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("${prefix}.fasta.gz", optional: true),
        fastq: file("${prefix}.fastq.gz", optional: true),
        sam: file("${prefix}.sam", optional: true),
        bam: file("${prefix}.bam", optional: true),
        cram: file("${prefix}.cram", optional: true),
    )

    script:
    prefix = output_prefix ?: id
    def args = hifitrimmer_trim_args ?: ''
    def suffix = args.contains('-f cram')
        ? 'cram'
        : args.contains('-f sam')
            ? 'sam'
            : args.contains('-f bam')
                ? 'bam'
                : args.contains('-f fastq') ? 'fastq.gz' : 'fasta.gz'

    // Check compatibility of input-output format combinations before the process runs
    def inputName = input.name.toLowerCase()
    if (inputName =~ /\.(fa|fasta)(\.gz)?$/ && suffix != 'fasta.gz') {
        error("ERROR: FASTA input can only produce FASTA output, but '-f ${suffix}' was requested.")
    }
    if (inputName =~ /\.(fq|fastq)(\.gz)?$/ && suffix in ['bam', 'sam', 'cram']) {
        error("ERROR: FASTQ input cannot produce ${suffix.toUpperCase()} output.")
    }
    if (input.name == "${prefix}.${suffix}") {
        error("ERROR: Output file '${prefix}.${suffix}' collides with input file name. Please set a different prefix via output_prefix or id.")
    }

    """
    hifi-trimmer trim \\
       -t ${task.cpus} \\
       ${args} \\
       -o ${prefix}.${suffix} \\
       ${input} \\
       ${bed}
    """

    stub:
    prefix = output_prefix ?: id
    def args = hifitrimmer_trim_args ?: ''
    def suffix = args.contains('-f cram')
        ? 'cram'
        : args.contains('-f sam')
            ? 'sam'
            : args.contains('-f bam')
                ? 'bam'
                : args.contains('-f fastq') ? 'fastq.gz' : 'fasta.gz'
    """
    ${suffix.endsWith('.gz') ? "echo \"\" | gzip > ${prefix}.${suffix}" : "echo \"\" > ${prefix}.${suffix}"}
    echo ${args}
    """
}
