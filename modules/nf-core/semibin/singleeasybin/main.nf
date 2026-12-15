// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEMIBIN_SINGLEEASYBIN {
    tag id
    label 'process_medium'
    label 'process_gpu'

    conda "${task.accelerator ? "${moduleDir}/environment.gpu.yml" : "${moduleDir}/environment.yml"}"

    input:
    record(
        id: String,
        fasta: Path,
        bam: List<Path>,
        semibin_singleeasybin_args: String?,
        semibin_singleeasybin_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        csv: files("${prefix}/*.csv"),
        model: file("${prefix}/*.h5", optional: true),
        tsv: files("${prefix}/*.tsv"),
        output_fasta: files("${prefix}/output_bins/*.fa.gz", optional: true),
        log: file("${prefix}/SemiBinRun.log"),
    )

    script:
    def args = semibin_singleeasybin_args ?: ''
    def args2 = semibin_singleeasybin_args2 ?: ""
    prefix = output_prefix ?: id
    def engine = task.accelerator ? 'gpu' : 'cpu'
    """

    SemiBin2 \\
        ${args} \\
        single_easy_bin \\
        --input-fasta ${fasta} \\
        --input-bam ${bam.join(' ')} \\
        --output ${prefix} \\
        -t ${task.cpus} \\
        --engine ${engine} \\
        ${args2}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    touch ${prefix}/{contig_bins,recluster_bins_info}.tsv
    touch ${prefix}/{data,data_split}.csv
    touch ${prefix}/SemiBinRun.log
    mkdir ${prefix}/output_bins
    touch ${prefix}/output_bins/SemiBin_{0,1,2,3}.fa
    gzip  ${prefix}/output_bins/SemiBin*
    """
}
