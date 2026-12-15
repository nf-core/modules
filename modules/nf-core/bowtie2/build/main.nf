// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BOWTIE2_BUILD {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        bowtie2_build_args: String?
    )

    output:
    record(
        id: id,
        index: file('bowtie2'),
    )

    script:
    """
    mkdir bowtie2
    bowtie2-build ${bowtie2_build_args ?: ''} --threads ${task.cpus} ${fasta} bowtie2/${fasta.baseName}
    """

    stub:
    """
    mkdir bowtie2
    touch bowtie2/${fasta.baseName}.{1..4}.bt2
    touch bowtie2/${fasta.baseName}.rev.{1,2}.bt2
    """
}
