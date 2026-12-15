// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEMIBIN_CONCATENATEFASTA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastas: List<Path>,
        semibin_concatenatefasta_args: String?,
        semibin_concatenatefasta_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        concat_fasta: file("*.fasta*"),
        log: file("*.log"),
    )

    script:
    def args = semibin_concatenatefasta_args ?: ''
    def args2 = semibin_concatenatefasta_args2 ?: ''
    def prefix = output_prefix ?: id
    """
    SemiBin2 \\
        ${args} \\
        concatenate_fasta \\
        ${args2} \\
        --input-fasta ${fastas.join(' ')} \\
        --output .

    if [ -f concatenated.fa ]; then
       mv concatenated.fa ${prefix}.fasta
    fi

    if [ -f concatenated.fa.gz ]; then
       mv concatenated.fa.gz ${prefix}.fasta.gz
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    def stub_command = semibin_concatenatefasta_args ==~ /--compression/ ? "echo '' | gzip > ${prefix}.fasta.gz" : "echo '' > ${prefix}.fasta"
    """
    ${stub_command}
    touch SemiBinRun.log
    """
}
