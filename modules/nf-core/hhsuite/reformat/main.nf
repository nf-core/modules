// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HHSUITE_REFORMAT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        aln: Path,
        informat: String,
        outformat: String,
        hhsuite_reformat_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        msa: file("${prefix}.${outformat}.gz"),
    )

    script:
    def args = hhsuite_reformat_args ?: ''
    prefix = output_prefix ?: id
    def is_compressed = aln.extension == "gz" ? true : false
    def aln_name = is_compressed ? aln.baseName : "${aln}"
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${aln} > ${aln_name}
    fi

    reformat.pl \\
        ${args} \\
        ${informat} \\
        ${outformat} \\
        ${aln_name} \\
        ${prefix}.${outformat}

    gzip ${prefix}.${outformat}
    """

    stub:
    def args = hhsuite_reformat_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    echo "" | gzip > ${prefix}.${outformat}.gz
    """
}
