// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NEXTCLADE_DATASETGET {
    tag dataset
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        dataset: String,
        tag: String?,
        nextclade_datasetget_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        dataset: file(prefix, type: 'dir'),
    )

    script:
    def args = nextclade_datasetget_args ?: ''
    prefix = output_prefix ?: dataset
    def version = tag ? "--tag ${tag}" : ''
    """
    nextclade \\
        dataset \\
        get \\
        ${args} \\
        --name ${dataset} \\
        ${version} \\
        --output-dir ${prefix}
    """

    stub:
    prefix = output_prefix ?: dataset
    """
    mkdir -p ${prefix}
    touch ${prefix}/CHANGELOG.md
    touch ${prefix}/README.md
    touch ${prefix}/genome_annotation.gff3
    echo -e '\\t"tag": "2026-06-16--14-30-45Z"' > ${prefix}/pathogen.json
    touch ${prefix}/reference.fasta
    touch ${prefix}/sequences.fasta
    touch ${prefix}/tree.json
    """
}
