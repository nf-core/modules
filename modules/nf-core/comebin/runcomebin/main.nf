// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COMEBIN_RUNCOMEBIN {
    tag id
    label 'process_high'
    label 'process_gpu'

    conda "${task.accelerator ? "${moduleDir}/environment.gpu.yml" : "${moduleDir}/environment.yml"}"

    input:
    record(
        id: String,
        assembly: Path,
        bam: Set<Path>,
        comebin_runcomebin_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bam, 'bam/*'

    output:
    record(
        id: id,
        bins: files("${prefix}/comebin_res_bins/*.fa.gz"),
        tsv: file("${prefix}/comebin_res.tsv"),
        log: file("${prefix}/comebin.log"),
        embeddings: file("${prefix}/embeddings.npy"),
        covembeddings: file("${prefix}/covembeddings.npy"),
        embedding_ids: file("${prefix}/embedding_ids.txt"),
    )

    script:
    def args = comebin_runcomebin_args ?: ''
    prefix = output_prefix ?: id
    def device = task.accelerator ? 'cuda' : 'cpu'
    def clean_assembly = assembly.name.replaceFirst(/\.gz$/, '')
    // ISSUE: temporary files will be generated in the directory of the assembly file, following links, copying prevents that
    def setup_contigs = assembly.name == clean_assembly ? "cat ${assembly} > local_assembly.fasta" : "zcat ${assembly} > local_assembly.fasta"
    """
    ${setup_contigs}

    run_comebin.sh \\
        -t ${task.cpus} \\
        -d ${device} \\
        -a local_assembly.fasta \\
        -p bam/ \\
        -o . \\
        ${args}

    mv comebin_res ${prefix}

    gzip ${prefix}/comebin_res_bins/*.fa

    # avoid file name collisions
    for filename in ${prefix}/comebin_res_bins/*.fa.gz; do
        mv "\${filename}" "${prefix}/comebin_res_bins/${prefix}.\$(basename \${filename})"
    done

    # clean up
    rm local_assembly.fasta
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
    """
}
