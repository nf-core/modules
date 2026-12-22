// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BLAST_TBLASTN {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7d/7de8a915dc32a445b25cea285613ba057b541f3fc66b68e5b23ed3644983cbf6/data'
        : 'community.wave.seqera.io/library/blast:2.17.0--a51b330429a7bfa2'}"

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
    // BLAST looks for taxdb.btd, taxdb.bti and taxonomy4blast.sqlite3 in the working directory.
    // taxonomy4blast.sqlite3 is needed by -taxids/-taxidlist: without it they are ignored. Linked only if present.
    def taxdb_cmd = taxdb ? "ln -s ${taxdb}/taxdb.btd ${taxdb}/taxdb.bti .; if [ -e ${taxdb}/taxonomy4blast.sqlite3 ]; then ln -s ${taxdb}/taxonomy4blast.sqlite3 .; fi" : ""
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
