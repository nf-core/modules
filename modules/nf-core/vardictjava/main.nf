// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VARDICTJAVA {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: List<Path>,
        bais: List<Path>,
        bed: Path,
        fasta: Path,
        fasta_fai: Path,
        vardictjava_args: String?,
        var2vcf_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = vardictjava_args ?: '-c 1 -S 2 -E 3'
    def args2 = var2vcf_args ?: ''
    def args3 = bgzip_args ?: ''
    def prefix = output_prefix ?: id

    // Don't run test scripts when -fisher has been used by vardictjava
    def run_test = !args.contains("-fisher")

    def somatic = bams.size() == 2 ? true : false
    def input = somatic ? "-b \"${bams[0]}|${bams[1]}\"" : "-b ${bams.join(' ')}"
    def test = run_test ? somatic ? "| testsomatic.R" : "| teststrandbias.R" : ""
    def convert_to_vcf = somatic ? "var2vcf_paired.pl" : "var2vcf_valid.pl"
    """
    export JAVA_OPTS='"-Xms${task.memory.toMega() / 4}m" "-Xmx${task.memory.toGiga()}g" "-Dsamjdk.reference_fasta=${fasta}"'
    vardict-java \\
        ${args} \\
        ${input} \\
        -th ${task.cpus} \\
        -G ${fasta} \\
        ${bed} \\
    ${test} \\
    | ${convert_to_vcf} \\
        ${args2} \\
    | bgzip ${args3} --threads ${task.cpus} > ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo '' | gzip > ${prefix}.vcf.gz
    """
}
