// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SNPEFF_DOWNLOAD {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        snpeff_db: String,
        snpeff_download_args: String?
    )

    output:
    record(
        id: id,
        cache: file('snpeff_cache', type: 'dir'),
    )

    script:
    def args = snpeff_download_args ?: ''
    def avail_mem = 6144
    if (!task.memory) {
        log.info('[snpEff] Available memory not known - defaulting to 6GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    snpEff \\
        -Xmx${avail_mem}M \\
        download ${snpeff_db} \\
        -dataDir \${PWD}/snpeff_cache \\
        ${args}
    """

    stub:
    """
    mkdir -p snpeff_cache/${snpeff_db}

    touch snpeff_cache/${snpeff_db}/sequence.I.bin
    touch snpeff_cache/${snpeff_db}/sequence.bin
    """
}
