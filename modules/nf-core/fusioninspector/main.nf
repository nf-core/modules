// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FUSIONINSPECTOR {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        fusion_list: Path,
        reference: Path,
        fusioninspector_args: String?,
        fusioninspector_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*FusionInspector.fusions.tsv", optional: true),
        out_gtf: file("fi_workdir/*.gtf", optional: true),
        log: file("*FusionInspector.log", optional: true),
        html: file("*html", optional: true),
        abridged_tsv: file("*abridged.tsv", optional: true),
        igv_inputs: file("IGV_inputs", type: 'dir', optional: true),
        fi_workdir: file("fi_workdir", type: 'dir', optional: true),
        chckpts_dir: file("chckpts_dir", type: 'dir', optional: true),
    )

    script:
    def prefix = output_prefix ?: id
    def fasta = single_end ? "--left_fq ${reads[0]}" : "--left_fq ${reads[0]} --right_fq ${reads[1]}"
    def args = fusioninspector_args ?: ''
    def args2 = fusioninspector_args2 ?: ''
    """
    FusionInspector \\
        --fusions ${fusion_list} \\
        --genome_lib ${reference} \\
        ${fasta} \\
        --CPU ${task.cpus} \\
        -O . \\
        --out_prefix ${prefix} \\
        --vis ${args} ${args2}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch FusionInspector.log
    touch ${prefix}.FusionInspector.fusions.abridged.tsv
    touch ${prefix}.FusionInspector.fusions.tsv
    touch ${prefix}.fusion_inspector_web.html
    mkdir -p chckpts_dir
    mkdir -p fi_workdir
    touch fi_workdir/${prefix}.gtf
    mkdir -p IGV_inputs
    """
}
