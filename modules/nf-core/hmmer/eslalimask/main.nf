// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.


nextflow.enable.types = true

process HMMER_ESLALIMASK {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        unmaskedaln: Path,
        maskfile: Path?,
        fmask_rf: Boolean,
        fmask_all: Boolean,
        gmask_rf: Boolean,
        gmask_all: Boolean,
        pmask_rf: Boolean,
        pmask_all: Boolean,
        hmmer_eslalimask_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        maskedaln: file("*.masked.sthlm.gz"),
        fmask_rf: file("*.fmask-rf.gz", optional: true),
        fmask_all: file("*.fmask-all.gz", optional: true),
        gmask_rf: file("*.gmask-rf.gz", optional: true),
        gmask_all: file("*.gmask-all.gz", optional: true),
        pmask_rf: file("*.pmask-rf.gz", optional: true),
        pmask_all: file("*.pmask-all.gz", optional: true),
    )

    script:
    def args = hmmer_eslalimask_args ?: ''
    def prefix = output_prefix ?: id
    def fmask_rfarg = fmask_rf ? "--fmask-rf ${prefix}.fmask-rf" : ""
    def fmask_allarg = fmask_all ? "--fmask-all ${prefix}.fmask-all" : ""
    def gmask_rfarg = gmask_rf ? "--gmask-rf ${prefix}.gmask-rf" : ""
    def gmask_allarg = gmask_all ? "--gmask-all ${prefix}.gmask-all" : ""
    def pmask_rfarg = pmask_rf ? "--pmask-rf ${prefix}.pmask-rf" : ""
    def pmask_allarg = pmask_all ? "--pmask-all ${prefix}.pmask-all" : ""
    """
    esl-alimask \\
        ${fmask_rfarg} \\
        ${fmask_allarg} \\
        ${gmask_rfarg} \\
        ${gmask_allarg} \\
        ${pmask_rfarg} \\
        ${pmask_allarg} \\
        -o ${prefix}.masked.sthlm \\
        ${args} ${unmaskedaln} ${maskfile?.name ?: ''}

    gzip ${prefix}.*mask*
    """

    stub:

    def prefix = output_prefix ?: id
    def fmask_rfarg = fmask_rf ? "touch ${prefix}.fmask-rf" : ""
    def fmask_allarg = fmask_all ? "touch ${prefix}.fmask-all" : ""
    def gmask_rfarg = gmask_rf ? "touch ${prefix}.gmask-rf" : ""
    def gmask_allarg = gmask_all ? "touch ${prefix}.gmask-all" : ""
    def pmask_rfarg = pmask_rf ? "touch ${prefix}.pmask-rf" : ""
    def pmask_allarg = pmask_all ? "touch ${prefix}.pmask-all" : ""

    """
    touch ${prefix}.masked.sthlm
    ${fmask_rfarg}
    ${fmask_allarg}
    ${gmask_rfarg}
    ${gmask_allarg}
    ${pmask_rfarg}
    ${pmask_allarg}

    gzip ${prefix}.*mask*
    """
}
