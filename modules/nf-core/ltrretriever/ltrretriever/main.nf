// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LTRRETRIEVER_LTRRETRIEVER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        genome: Path,
        harvest: Path?,
        finder: Path?,
        mgescan: Path?,
        non_tgca: Path?,
        ltrretriever_ltrretriever_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        log: file("*.log"),
        pass_list: file("${prefix}.pass.list", optional: true),
        pass_list_gff: file("*.pass.list.gff3", optional: true),
        ltrlib: files("*.LTRlib.fa", optional: true),
        annotation_out: file("${prefix}.out", optional: true),
        annotation_gff: file("*.out.gff3", optional: true),
    )

    script:
    def args = ltrretriever_ltrretriever_args ?: ''
    prefix = output_prefix ?: id
    def inharvest = harvest ? "-inharvest ${harvest}" : ''
    def infinder = finder ? "-infinder ${finder}" : ''
    def inmgescan = mgescan ? "-inmgescan ${mgescan}" : ''
    def non_tgca_file = non_tgca ? "-nonTGCA ${non_tgca}" : ''
    """
    LTR_retriever \\
        -genome ${genome} \\
        ${inharvest} \\
        ${infinder} \\
        ${inmgescan} \\
        ${non_tgca_file} \\
        -threads ${task.cpus} \\
        ${args} \\
        &> >(tee "${prefix}.log" 2>&1) \\
        || echo "Errors from LTR_retriever printed to ${prefix}.log"

    mv "${genome}.mod.pass.list"       "${prefix}.pass.list"       || echo ".pass.list was not produced"
    mv "${genome}.mod.pass.list.gff3"  "${prefix}.pass.list.gff3"  || echo ".pass.list.gff3 was not produced"
    mv "${genome}.mod.LTRlib.fa"       "${prefix}.LTRlib.fa"       || echo ".LTRlib.fa was not produced"
    mv "${genome}.mod.out"             "${prefix}.out"             || echo ".out was not produced"
    mv "${genome}.mod.out.gff3"        "${prefix}.out.gff3"        || echo ".out.gff3 was not produced"
    """

    stub:
    def args = ltrretriever_ltrretriever_args ?: ''
    prefix = output_prefix ?: id
    def touch_out = args.contains('-noanno') ? '' : "touch ${prefix}.out"
    def touch_out_gff = args.contains('-noanno') ? '' : "touch ${prefix}.out.gff3"
    """
    touch "${prefix}.log"
    touch "${prefix}.pass.list"
    touch "${prefix}.pass.list.gff3"
    touch "${prefix}.LTRlib.fa"
    ${touch_out}
    ${touch_out_gff}
    """
}
