// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SOMALIER_EXTRACT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        fasta: Path,
        fai: Path,
        sites: Path,
        somalier_extract_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        extract: file("*.somalier"),
    )

    script:
    def args = somalier_extract_args ?: ''
    def prefix = output_prefix ?: id
    """
    somalier extract \\
        --sites ${sites} \\
        -f ${fasta} \\
        ${input} \\
        ${args}

    # single-sample input: name the output after the prefix (as in the stub) instead of the SM tag,
    # so identical SM tags cannot collide downstream; multi-sample VCFs keep one file per sample
    if [ ! -f "${prefix}.somalier" ] && [ \$(ls *.somalier | wc -l) -eq 1 ]; then
        mv *.somalier "${prefix}.somalier"
    fi
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.somalier
    """
}
