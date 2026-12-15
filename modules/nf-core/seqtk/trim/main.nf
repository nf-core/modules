// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQTK_TRIM {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        seqtk_trim_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files("*.fastq.gz"),
    )

    script:
    def args = seqtk_trim_args ?: ''
    def prefix = output_prefix ?: id
    """
    printf "%s\\n" ${reads.join(' ')} | while read f;
    do
        seqtk \\
            trimfq \\
            ${args} \\
            \$f \\
            | gzip --no-name > ${prefix}_\$(basename \$f)
    done
    """

    stub:
    def prefix = output_prefix ?: id
    """
    printf "%s\\n" ${reads.join(' ')} | while read f;
    do
        touch ${prefix}_\$(basename \$f)
    done
    """
}
