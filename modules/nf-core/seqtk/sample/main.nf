// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SEQTK_SAMPLE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e0/e0f5d5f293280aeb7ee6d402c45d4995e65d3787ae6b77c258ea0cb94a78d5cf/data'
        : 'community.wave.seqera.io/library/seqtk:1.5--11f0b914c2adc7c7'}"

    input:
    tuple val(meta), path(reads), val(sample_size)

    output:
    tuple val(meta), path("*.fastq.gz"), emit: reads
    tuple val("${task.process}"), val('seqtk'), eval("seqtk 2>&1 | sed -n 's/^Version: //p'"), emit: versions_seqtk, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (!(args ==~ /.*\ -s\ ?[0-9]+.*/)) {
        args += " -s100"
    }
    if ( !sample_size ) {
        error "SEQTK/SAMPLE must have a sample_size value included"
    }
    """
    printf "%s\\n" $reads | while read f;
    do
        out=\$(basename \$f | sed 's/\\.f\\(ast\\)\\?q\\.gz\$/.fastq.gz/')
        seqtk \\
            sample \\
            $args \\
            \$f \\
            $sample_size \\
            | gzip --no-name > ${prefix}_\${out}
    done
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    printf "%s\\n" $reads | while read f;
    do
        out=\$(basename \$f | sed 's/\\.f\\(ast\\)\\?q\\.gz\$/.fastq.gz/')
        echo | gzip --no-name > ${prefix}_\${out}
    done
    """

}
