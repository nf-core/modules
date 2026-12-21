// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BLAST_TBLASTN {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/48/4845ad74dd459a24f390f9929801119fcf93df10161cc65292e8f416ffc05682/data'
        : 'community.wave.seqera.io/library/blast:2.17.0--9196f264d54655d4'}"

    input:
    tuple val(meta) , path(fasta)
    tuple val(meta2), path(db)
    path taxdb

    output:
    tuple val(meta), path('*.txt'), emit: txt
    tuple val("${task.process}"), val("tblastn"), eval("tblastn -version 2>&1 | sed 's/^.*tblastn: //; s/ .*//'"), topic: versions, emit: versions_tblastn

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def is_compressed = fasta.getExtension() == "gz" ? true : false
    def fasta_name = is_compressed ? fasta.getBaseName() : fasta
    // BLAST looks for taxdb.btd and taxdb.bti in the working directory
    def taxdb_cmd = taxdb ? "ln -s ${taxdb}/taxdb.btd ${taxdb}/taxdb.bti ." : ""
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi
    ${taxdb_cmd}

    DB=`find -L ./ -name "*.nal" | sed 's/\\.nal\$//'`
    if [ -z "\$DB" ]; then
        DB=`find -L ./ -name "*.nin" | sed 's/\\.nin\$//'`
    fi
    echo Using \$DB

    tblastn \\
        -num_threads ${task.cpus} \\
        -db \$DB \\
        -query ${fasta_name} \\
        ${args} \\
        -out ${prefix}.txt

    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.txt

    """
}
