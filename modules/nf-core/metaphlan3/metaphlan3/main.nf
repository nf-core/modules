// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METAPHLAN3_METAPHLAN3 {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        input: List<Path>,
        db_metaphlan: Path,
        metaphlan3_metaphlan3_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        profile: file("*_profile.txt"),
        biom: file("*.biom"),
        bt2out: file('*.bowtie2out.txt', optional: true),
    )

    script:
    def args = metaphlan3_metaphlan3_args ?: ''
    def prefix = output_prefix ?: id
    def input_type = (input.join(' ').endsWith(".fastq.gz") || input.join(' ').endsWith(".fq.gz")) ? "--input_type fastq" : (input.join(' ').contains(".fasta")) ? "--input_type fasta" : (input.join(' ').endsWith(".bowtie2out.txt")) ? "--input_type bowtie2out" : "--input_type sam"
    def input_data = (input_type.contains("fastq")) && !single_end ? "${input[0]},${input[1]}" : input.join(' ')
    def bowtie2_out = input_type == "--input_type bowtie2out" || input_type == "--input_type sam" ? '' : "--bowtie2out ${prefix}.bowtie2out.txt"

    """
    BT2_DB=`find -L "${db_metaphlan}" -name "*rev.1.bt2" -exec dirname {} \\;`

    metaphlan \\
        --nproc ${task.cpus} \\
        ${input_type} \\
        ${input_data} \\
        ${args} \\
        ${bowtie2_out} \\
        --bowtie2db \$BT2_DB \\
        --biom ${prefix}.biom \\
        --output_file ${prefix}_profile.txt

    """

    stub:
    def prefix = output_prefix ?: id
    def input_type = (input.join(' ').endsWith(".fastq.gz") || input.join(' ').endsWith(".fq.gz")) ? "--input_type fastq" : (input.join(' ').contains(".fasta")) ? "--input_type fasta" : (input.join(' ').endsWith(".bowtie2out.txt")) ? "--input_type bowtie2out" : "--input_type sam"
    def bowtie2_required = !(input_type == "--input_type bowtie2out" || input_type == "--input_type sam")
    """
    ${bowtie2_required ? "touch ${prefix}.bowtie2out.txt" : ""}

    touch ${prefix}.biom
    touch ${prefix}_profile.txt

    """
}
