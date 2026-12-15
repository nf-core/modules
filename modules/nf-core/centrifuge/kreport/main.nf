// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CENTRIFUGE_KREPORT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        report: Path,
        db: Path,
        centrifuge_kreport_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        kreport: file('*.txt'),
    )

    script:
    def prefix = output_prefix ?: id
    """
    db_name=`find -L ${db} -name "*.1.cf" -not -name "._*"  | sed 's/\\.1.cf\$//'`
    centrifuge-kreport \\
        ${centrifuge_kreport_args ?: ''} \\
        -x \$db_name \\
        ${report} > ${prefix}.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
