// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FINALETOOLKIT_MDS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        motifs: Path,
        finaletoolkit_mds_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}.tsv"),
    )

    script:
    prefix = output_prefix ?: "${id}_mds"
    // NOTE: finaletoolkit outputs to stdout without any other information
    // To make it more useful, this module redirects the outputs to a TSV
    """

    export MPLCONFIGDIR=.

    echo -e "sample\tmds" > ${prefix}.tsv

    finaletoolkit \\
        mds \\
        ${motifs} \\
        ${finaletoolkit_mds_args ?: ''} | \\
        sed 's/^/${id}\t/1' >> ${prefix}.tsv
    """

    stub:
    prefix = output_prefix ?: "${id}_mds"
    """
    echo ${finaletoolkit_mds_args ?: ''}

    touch "${prefix}.tsv"
    """
}
