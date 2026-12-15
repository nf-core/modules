// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FINALETOOLKIT_ENDMOTIFS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        genome: Path,
        finaletoolkit_endmotifs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}.tsv"),
    )

    script:
    def args = finaletoolkit_endmotifs_args ?: ''
    prefix = output_prefix ?: "${id}_motifs"
    """
    export MPLCONFIGDIR='./tmp'

    finaletoolkit \\
        end-motifs \\
        -w ${task.cpus} \\
        ${bam} \\
        ${genome} \\
        ${args} \\
        -o "${prefix}.tsv"
    """

    stub:
    def args = finaletoolkit_endmotifs_args ?: ''
    prefix = output_prefix ?: "${id}_motifs"
    """
    echo ${args}

    touch "${prefix}.tsv"
    """
}
