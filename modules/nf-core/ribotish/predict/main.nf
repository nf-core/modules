// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RIBOTISH_PREDICT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam_ribo: List<Path>?,
        bai_ribo: List<Path>?,
        bam_ti: List<Path>?,
        bai_ti: List<Path>?,
        fasta: Path,
        gtf: Path,
        candidate_orfs: Path?,
        para_ribo: List<Path>?,
        para_ti: List<Path>?,
        reference_gtf: Path?,
        ribotish_predict_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs reference_gtf, 'secondary.gtf'

    output:
    record(
        id: id,
        predictions: file("*_pred.txt"),
        all: file("*_all.txt"),
        transprofile: file("*_transprofile.py"),
    )

    script:
    def args = ribotish_predict_args ?: ''
    def prefix = output_prefix ?: id
    def reference_gtf_arg = reference_gtf ? "-a ${reference_gtf}" : ''

    def ribo_bam_cmd = ''
    def ti_bam_cmd = ''
    if (bam_ribo) {
        ribo_bam_cmd = "-b ${bam_ribo.join(',')}"
        if (para_ribo) {
            ribo_bam_cmd += " --ribopara ${para_ribo.join(',')}"
        }
    }
    if (bam_ti) {
        ti_bam_cmd = "-t ${bam_ti.join(',')}"
        if (para_ti) {
            ti_bam_cmd += " --tisparapara  ${para_ti.join(',')}"
        }
    }
    """
    ribotish predict \\
        ${ribo_bam_cmd} \\
        ${ti_bam_cmd} \\
        -f ${fasta} \\
        -g ${gtf} \\
        ${reference_gtf_arg} \\
        -o ${prefix}_pred.txt \\
        --allresult ${prefix}_all.txt \\
        --transprofile ${prefix}_transprofile.py \\
        -p ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_pred.txt
    touch ${prefix}_all.txt
    touch ${prefix}_transprofile.py
    """
}
