// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BREWERY_INDEX {
    tag "${fasta}"
    // NOTE needs about 2.4N memory, where N is the size of the reference: 7.5 GB for hg38
    // source: https://github.com/grenaud/brewery/blob/v1.0.2/docs/STATUS.md
    // A gzipped FASTA is assumed to be compressed about 4x
    memory { Math.max((fasta.extension == 'gz' ? 12 : 3) * fasta.size(), 1.GB.toBytes()).B }

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/bb/bb4777fc4ecd80002a5917ffc26e7d5b5a403bc071709034a15513490ead2886/data'
        : 'community.wave.seqera.io/library/brewery:1.0.2--e3c7ab9a1f492337'}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("brewery"), emit: index
    tuple val("${task.process}"), val('brewery'), eval("brewery version | sed -n 's/^brewery //p'"), topic: versions, emit: versions_brewery

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${fasta.baseName}"
    """
    mkdir brewery
    brewery \\
        index \\
        ${args} \\
        -p "brewery/${prefix}" \\
        ${fasta}
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${fasta.baseName}"
    """
    echo ${args}

    mkdir brewery
    touch "brewery/${prefix}.amb"
    touch "brewery/${prefix}.ann"
    touch "brewery/${prefix}.pac"
    touch "brewery/${prefix}.rybwt"
    touch "brewery/${prefix}.ryhi"
    touch "brewery/${prefix}.rysa"
    """
}
