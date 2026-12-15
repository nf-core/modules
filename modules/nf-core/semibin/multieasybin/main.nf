// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEMIBIN_MULTIEASYBIN {
    tag id
    label 'process_medium'
    label 'process_gpu'

    conda "${task.accelerator ? "${moduleDir}/environment.gpu.yml" : "${moduleDir}/environment.yml"}"

    input:
    record(
        id: String,
        fasta: Path,
        bam: List<Path>?,
        depths: List<Path>?,
        semibin_multieasybin_args: String?,
        semibin_multieasybin_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bins: files("${prefix}/bins/*.fa.gz"),
        csv: files("${prefix}/samples/*/*.csv"),
        tsv: files("${prefix}/samples/*/*.tsv"),
        log: file("${prefix}/SemiBinRun.log"),
    )

    script:
    def args = semibin_multieasybin_args ?: ''
    def args2 = semibin_multieasybin_args2 ?: ""
    prefix = output_prefix ?: id
    def engine = task.accelerator ? 'gpu' : 'cpu'

    def input_depth = bam ? "--input-bam ${bam.join(' ')}" : "--abundance ${depths.join(' ')}"
    """
    SemiBin2 \\
        ${args} \\
        multi_easy_bin \\
        --input-fasta ${fasta} \\
        ${input_depth} \\
        --output ${prefix} \\
        -t ${task.cpus} \\
        --engine ${engine} \\
        ${args2}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/samples/S1/
    mkdir -p ${prefix}/samples/S2/
    mkdir -p ${prefix}/bins

    touch ${prefix}/samples/{S1,S2}/{contig_bins,recluster_bins_info}.tsv
    touch ${prefix}/samples/{S1,S2}/{data,data_cov,data_split}.csv
    touch ${prefix}/SemiBinRun.log

    echo "" | gzip > ${prefix}/bins/S1_SemiBin_0.fa.gz
    echo "" | gzip > ${prefix}/bins/S1_SemiBin_1.fa.gz
    echo "" | gzip > ${prefix}/bins/S2_SemiBin_0.fa.gz
    echo "" | gzip > ${prefix}/bins/S2_SemiBin_1.fa.gz
    """
}
