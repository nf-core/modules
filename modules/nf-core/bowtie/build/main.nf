// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BOWTIE_BUILD {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file('bowtie'),
    )

    script:
    def prefix = output_prefix ?: id
    """
    mkdir -p bowtie
    bowtie-build --threads ${task.cpus} ${fasta} bowtie/${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p bowtie
    touch bowtie/${prefix}.1.ebwt
    touch bowtie/${prefix}.2.ebwt
    touch bowtie/${prefix}.3.ebwt
    touch bowtie/${prefix}.4.ebwt
    touch bowtie/${prefix}.rev.1.ebwt
    touch bowtie/${prefix}.rev.2.ebwt
    """
}
