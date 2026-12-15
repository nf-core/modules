// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TCOFFEE_IRMSD {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        msa: Path,
        template: Path,
        structures: List<Path>,
        tcoffee_irmsd_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        irmsd: file("${prefix}.irmsd"),
    )

    script:
    def args = tcoffee_irmsd_args ?: ''
    prefix = output_prefix ?: msa.baseName
    """
    export TEMP='./'

    if [[ \$(basename ${msa}) == *.gz ]] ; then
        unpigz -f ${msa}
    fi

    t_coffee -other_pg irmsd \
        \$(basename ${msa} .gz) \
        ${args} \
        -template_file ${template} > ${prefix}.irmsd
    """

    stub:
    prefix = output_prefix ?: msa.baseName
    """
    # Otherwise, tcoffee will crash when calling its version
    export TEMP='./'
    touch ${prefix}.irmsd
    """
}
