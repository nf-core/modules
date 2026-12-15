// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_READWRITER {
    tag id
    label 'process_medium'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        index: List<Path>,
        fasta: Path?,
        fai: Path?,
        sentieon_readwriter_args: String?,
        sentieon_readwriter_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file(prefix),
        index: file("${prefix}.${index_ext}"),
        output_index: tuple(file(prefix), file("${prefix}.${index_ext}")),
    )

    script:


    def args = sentieon_readwriter_args ?: ''
    def args2 = sentieon_readwriter_args2 ?: ''
    def input_str = input.toSorted { in -> in.name }.collect { in -> "-i ${in}" }.join(' ')
    def reference = fasta ? "-r ${fasta}" : ''

    // bam -> bam: prefix = "<filename>.bam"
    // bam -> cram: prefix = "<filename>.cram"
    // cram -> cram: prefix = "<filename>.cram"
    prefix = output_prefix ?: "${id}.bam"
    index_ext = prefix.tokenize('.')[-1] == "bam" ? "bai" : "crai"

    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""
    """
    ${sentieonLicense}

    sentieon \\
        driver \\
        -t ${task.cpus} \\
        ${reference} \\
        ${args} \\
        ${input_str} \\
        --algo ReadWriter \\
        ${args2} \\
        ${prefix}

    """

    stub:
    prefix = output_prefix ?: "${id}.cram"
    index_ext = prefix.tokenize('.')[-1] == "bam" ? "bai" : "crai"
    """

    touch ${prefix}
    touch ${prefix}.${index_ext}

    """
}
