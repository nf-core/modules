// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_SPLITHEADER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        samtools_splitheader_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        readgroup: file("*_readgroups.txt"),
        programs: file("*_programs.txt"),
        sequences: file("*_sequences.txt"),
    )

    script:
    def args = samtools_splitheader_args ?: ''
    def prefix = output_prefix ?: id
    """
    samtools \\
        view \\
        -H \\
        ${args} \\
        ${input} \\
    | tee \\
        >( grep '^@RG' > ${prefix}_readgroups.txt ) \
        >( grep '^@PG' > ${prefix}_programs.txt ) \
        >( grep '^@SQ' > ${prefix}_sequences.txt ) \
     > /dev/null
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo -e "@RG\\tID:${prefix}\\tSM:${prefix}\\tPL:ILLUMINA" > ${prefix}_readgroups.txt
    echo -e "@PG\\tID:samtools.4\\tPN:samtools\\tPP:samtools.3\\tVN:1.22.1\\tCL:samtools view -H ${input}" > ${prefix}_programs.txt
    echo -e "@SQ\\tSN:chr1\\tLN:10000" > ${prefix}_sequences.txt
    """
}
