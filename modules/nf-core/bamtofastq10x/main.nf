// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAMTOFASTQ10X {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bamtofastq10x_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("**/*.fastq.gz"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    bamtofastq \\
        ${bamtofastq10x_args ?: ''} \\
        ${bam} \\
        ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/bamtofastq10x
    echo "" | gzip > ${prefix}/bamtofastq10x/bamtofastq.fastq.gz
    """
}
