// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OATK {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        mito_hmm_files: List<Path>?,
        pltd_hmm_files: List<Path>?,
        oatk_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mito_fasta: file("*mito.ctg.fasta", optional: true),
        pltd_fasta: file("*pltd.ctg.fasta", optional: true),
        mito_bed: file("*mito.ctg.bed", optional: true),
        pltd_bed: file("*pltd.ctg.bed", optional: true),
        mito_utg_bed: file("*mito.bed", optional: true),
        pltd_utg_bed: file("*pltd.bed", optional: true),
        mito_gfa: file("*mito.gfa", optional: true),
        pltd_gfa: file("*pltd.gfa", optional: true),
        annot_mito_txt: file("*annot_mito.txt", optional: true),
        annot_pltd_txt: file("*annot_pltd.txt", optional: true),
        final_gfa: file("*utg.final.gfa", optional: true),
        initial_gfa: file("*utg.gfa", optional: true),
        oatk_log: file("*.log"),
    )

    script:
    def args = oatk_args ?: ''
    def prefix = output_prefix ?: id
    def mito_hmm_arg = mito_hmm_files ? "-m ${mito_hmm_files.find { hmm -> hmm.extension =~ /fam|hmm/ }}" : ""
    def pltd_hmm_arg = pltd_hmm_files ? "-p ${pltd_hmm_files.find { hmm -> hmm.extension =~ /fam|hmm/ }}" : ""
    """
    oatk \\
        ${args} \\
        ${mito_hmm_arg} \\
        ${pltd_hmm_arg} \\
        -t ${task.cpus} \\
        -o ${prefix} \\
        ${reads.join(' ')} \\
        2>| >(tee ${prefix}.log >&2)
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.annot_mito.txt
    touch ${prefix}.annot_pltd.txt

    touch ${prefix}.mito.gfa
    touch ${prefix}.mito.bed
    touch ${prefix}.mito.ctg.bed
    touch ${prefix}.mito.ctg.fasta

    touch ${prefix}.pltd.gfa
    touch ${prefix}.pltd.bed
    touch ${prefix}.pltd.ctg.bed
    touch ${prefix}.pltd.ctg.fasta

    touch ${prefix}.utg.gfa
    touch ${prefix}.utg.final.gfa

    touch ${prefix}.log
    """
}
