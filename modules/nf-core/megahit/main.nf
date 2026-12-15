// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MEGAHIT {
    tag id
    label 'process_high'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean?,
        reads1: List<Path>,
        reads2: List<Path>?,
        megahit_args: String?,
        pigz_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        contigs: file("*.contigs.fa.gz"),
        k_contigs: files("intermediate_contigs/k*.contigs.fa.gz"),
        addi_contigs: files("intermediate_contigs/k*.addi.fa.gz"),
        local_contigs: files("intermediate_contigs/k*.local.fa.gz"),
        kfinal_contigs: files("intermediate_contigs/k*.final.contigs.fa.gz"),
        log: file('*.log'),
    )

    script:
    def args = megahit_args ?: ''
    def args2 = pigz_args ?: ''
    def prefix = output_prefix ?: id
    def reads_command = single_end || !reads2 ? "-r ${reads1.join(',')}" : "-1 ${reads1.join(',')} -2 ${reads2.join(',')}"
    """
    megahit \\
        ${args} \\
        -t ${task.cpus} \\
        ${reads_command} \\
        --out-prefix ${prefix}

    pigz \\
        --no-name \\
        -p ${task.cpus} \\
        ${args2} \\
        megahit_out/*.fa \\
        megahit_out/intermediate_contigs/*.fa

    mv megahit_out/* .
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p intermediate_contigs
    echo "" | gzip > ${prefix}.contigs.fa.gz
    echo "" | gzip > intermediate_contigs/k21.contigs.fa.gz
    echo "" | gzip > intermediate_contigs/k21.addi.fa.gz
    echo "" | gzip > intermediate_contigs/k21.local.fa.gz
    echo "" | gzip > intermediate_contigs/k21.final.contigs.fa.gz
    touch ${prefix}.log
    """
}
