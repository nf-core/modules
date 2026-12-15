// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process REPEATMASKER_RMOUTTOGFF3 {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        out: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff3: file("*.gff3"),
    )

    script:
    def prefix = output_prefix ?: id

    """
    rm_path=\$(dirname \$(realpath \$(which RepeatMasker)))

    PERL5LIB=\$rm_path rmOutToGFF3.pl \\
        ${out} \\
        > ${prefix}.gff3
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gff3
    """
}
