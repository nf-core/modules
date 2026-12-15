// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VG_CONSTRUCT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        tbis: List<Path>,
        insertions_fasta: Path?,
        fasta: Path?,
        fasta_fai: Path?,
        vg_construct_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        graph: file("*.vg"),
    )

    script:
    def args = vg_construct_args ?: ''
    prefix = output_prefix ?: id

    def mode = input.join(' ').endsWith(".vcf.gz") ? 'vcf' : 'msa'

    def input_files = mode == 'vcf' ? input.collect { vcf_file -> "--vcf ${vcf_file}" }.join(" ") : "--msa ${input.join(' ')}"
    def reference = mode == 'vcf' ? "--reference ${fasta?.name ?: ''}" : ""

    def insertions = insertions_fasta ? "--insertions ${insertions_fasta}" : ""

    """
    vg construct \\
        ${args} \\
        --threads ${task.cpus} \\
        ${reference} \\
        ${input_files} \\
        ${insertions} \\
        > ${prefix}.vg
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.vg
    """
}
