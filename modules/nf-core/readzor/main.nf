process READZOR {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/2a/2ad1ded3a85d42238f3023f2a084e511031b0bb47c4441a6f294a3047dd4543a/data' :
        'community.wave.seqera.io/library/readzor:0.7.5--e464d24d25b7b17b' }"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.readzor.fastq.gz")        , emit: reads
    tuple val(meta), path("*.readzor.singles.fastq.gz"), emit: singles , optional: true
    tuple val(meta), path("*.readzor.rejected.fastq.gz"), emit: rejected, optional: true
    tuple val(meta), path("*.readzor.summary.txt")     , emit: summary
    tuple val(meta), path("*.readzor.log")             , emit: log
    tuple val("${task.process}"), val('readzor'), eval("readzor --version 2>&1 | sed 's/Readzor version: //'"), emit: versions_readzor, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (meta.single_end) {
        """
        [ ! -f ${prefix}.fastq.gz ] && ln -sf ${reads} ${prefix}.fastq.gz

        readzor \\
            --input-unpaired ${prefix}.fastq.gz \\
            --output readzor_out \\
            --threads ${task.cpus} \\
            --gzip \\
            ${args}

        cd readzor_out/Readzor_results_*
        mv ${prefix}_filtered.fastq.gz          ../../${prefix}.readzor.fastq.gz
        [ -f ${prefix}_rejected.fastq.gz ] && mv ${prefix}_rejected.fastq.gz ../../${prefix}.readzor.rejected.fastq.gz
        mv results_summary.txt                  ../../${prefix}.readzor.summary.txt
        mv Readzor_log.txt                      ../../${prefix}.readzor.log
        cd ../..
        true
        """
    } else {
        """
        [ ! -f ${prefix}_1.fastq.gz ] && ln -sf ${reads[0]} ${prefix}_1.fastq.gz
        [ ! -f ${prefix}_2.fastq.gz ] && ln -sf ${reads[1]} ${prefix}_2.fastq.gz

        readzor \\
            --input-paired ${prefix}_1.fastq.gz ${prefix}_2.fastq.gz \\
            --output readzor_out \\
            --threads ${task.cpus} \\
            --gzip \\
            ${args}

        cd readzor_out/Readzor_results_*
        mv ${prefix}_R1_paired_filtered.fastq.gz ../../${prefix}_1.readzor.fastq.gz
        mv ${prefix}_R2_paired_filtered.fastq.gz ../../${prefix}_2.readzor.fastq.gz
        [ -f ${prefix}_R1_unpaired_filtered.fastq.gz ] && mv ${prefix}_R1_unpaired_filtered.fastq.gz ../../${prefix}_1.readzor.singles.fastq.gz
        [ -f ${prefix}_R2_unpaired_filtered.fastq.gz ] && mv ${prefix}_R2_unpaired_filtered.fastq.gz ../../${prefix}_2.readzor.singles.fastq.gz
        [ -f ${prefix}_R1_rejected.fastq.gz ] && mv ${prefix}_R1_rejected.fastq.gz ../../${prefix}_1.readzor.rejected.fastq.gz
        [ -f ${prefix}_R2_rejected.fastq.gz ] && mv ${prefix}_R2_rejected.fastq.gz ../../${prefix}_2.readzor.rejected.fastq.gz
        mv results_summary.txt                   ../../${prefix}.readzor.summary.txt
        mv Readzor_log.txt                       ../../${prefix}.readzor.log
        cd ../..
        true
        """
    }

    stub:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (meta.single_end) {
        """
        echo $args

        echo "" | gzip > ${prefix}.readzor.fastq.gz
        touch ${prefix}.readzor.summary.txt
        touch ${prefix}.readzor.log
        """
    } else {
        """
        echo $args

        echo "" | gzip > ${prefix}_1.readzor.fastq.gz
        echo "" | gzip > ${prefix}_2.readzor.fastq.gz
        echo "" | gzip > ${prefix}_1.readzor.singles.fastq.gz
        echo "" | gzip > ${prefix}_2.readzor.singles.fastq.gz
        touch ${prefix}.readzor.summary.txt
        touch ${prefix}.readzor.log
        """
    }
}
