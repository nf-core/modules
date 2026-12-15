// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAVANA_RUN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tumour: Path,
        tumour_index: Path,
        normal: Path,
        normal_index: Path,
        ref: Path,
        ref_index: Path,
        contigs: Path?,
        savana_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sv_breakpoints_vcf: file("${prefix}.sv_breakpoints.vcf"),
        sv_breakpoints_bedpe: file("${prefix}.sv_breakpoints.bedpe"),
        sv_breakpoints_read_support: file("${prefix}.sv_breakpoints_read_support.tsv"),
        inserted_sequences: file("${prefix}.inserted_sequences.fa"),
    )

    script:
    def args = savana_run_args ?: ''
    def contigs_arg = contigs ? "--contigs ${contigs}" : ''
    prefix = output_prefix ?: id
    """
    savana run \\
        --tumour ${tumour} \\
        --normal ${normal} \\
        --ref ${ref} \\
        --ref_index ${ref_index} \\
        --outdir "./outdir" \\
        --sample ${prefix} \\
        --threads ${task.cpus} \\
        ${contigs_arg} \\
        ${args}

    mv ./outdir/* .
    rmdir ./outdir
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch "${prefix}.sv_breakpoints.vcf"
    touch "${prefix}.sv_breakpoints.bedpe"
    touch "${prefix}.sv_breakpoints_read_support.tsv"
    touch "${prefix}.inserted_sequences.fa"
    """
}
