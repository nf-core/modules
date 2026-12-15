nextflow.enable.types = true

process VARDICTRUST {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: List<Path>,
        bais: List<Path>,
        bed: Path,
        fasta: Path,
        fasta_fai: Path,
        vardictrust_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = vardictrust_args ?: '-c 1 -S 2 -E 3 -z'
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: id

    // A lone BAM arrives as a 1-element List, so it never mis-dispatches as somatic
    def somatic = bams.size() == 2
    // The emitted shell keeps -b "tumor|normal" double-quoted so | is never a pipe
    def input = somatic ? "-b \"${bams[0]}|${bams[1]}\"" : "-b ${bams.join(' ')}"
    """
    set -o pipefail

    vardictrust \\
        ${args} \\
        ${input} \\
        -N "${id}" \\
        --threads ${task.cpus} \\
        -G ${fasta} \\
        ${bed} \\
        | bgzip ${args2} --threads ${task.cpus} > ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
