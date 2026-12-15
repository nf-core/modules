nextflow.enable.types = true

process COMEBINLLMOPT_COMEBINLLMOPT {
    tag id
    label 'process_high'
    label 'process_gpu'

    conda "${task.accelerator ? "${moduleDir}/environment.gpu.yml" : "${moduleDir}/environment.yml"}"

    input:
    record(
        id: String,
        assembly: Path,
        bam_or_bedgraph: Set<Path>,
        checkm2db: Path?,
        comebinllmopt_comebinllmopt_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bam_or_bedgraph, 'bam/*'

    output:
    record(
        id: id,
        bins: files("${prefix}/comebin_res_bins/*.fa.gz"),
        tsv: file("${prefix}/comebin_res.tsv"),
        log: file("${prefix}/comebin.log"),
        embeddings: file("${prefix}/embeddings.npy"),
        covembeddings: file("${prefix}/covembeddings.npy"),
        embedding_ids: file("${prefix}/embedding_ids.txt"),
        final_selection: file("${prefix}/final_selection.txt"),
    )

    script:
    def args = comebinllmopt_comebinllmopt_args ?: ''
    prefix = output_prefix ?: id
    def device = task.accelerator ? 'cuda' : 'cpu'
    def checkm2db_arg = checkm2db ? "-D ${checkm2db}" : ""
    """
    ## We are currently using pytorch 2.12.0 - it tries to get the username to create a
    ## tmpdir which is not available under docker: https://github.com/pytorch/pytorch/issues/140765
    ##
    ## Can be removed once this builds with a newer version!
    export TORCHINDUCTOR_CACHE_DIR=\$PWD/tmp/torchinductor_comebin/

    comebin-llmopt \\
        -t ${task.cpus} \\
        -d ${device} \\
        -a ${assembly} \\
        -p bam/ \\
        -o . \\
        -T tmp/ \\
        ${checkm2db_arg} \\
        ${args}

    mv comebin_res ${prefix}

    gzip ${prefix}/comebin_res_bins/*.fa

    # avoid file name collisions
    for filename in ${prefix}/comebin_res_bins/*.fa.gz; do
        mv "\${filename}" "${prefix}/comebin_res_bins/${prefix}.\$(basename \${filename})"
    done
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/comebin_res_bins

    echo "" | gzip > ${prefix}/comebin_res_bins/1.fa.gz
    echo "" | gzip > ${prefix}/comebin_res_bins/2.fa.gz

    touch ${prefix}/comebin_res.tsv
    touch ${prefix}/comebin.log
    touch ${prefix}/embeddings.npy
    touch ${prefix}/covembeddings.npy
    touch ${prefix}/embedding_ids.txt
    touch ${prefix}/final_selection.txt
    """
}
