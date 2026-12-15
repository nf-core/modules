// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPTITYPE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        seq_type: String,
        bam: List<Path>,
        bai: List<Path>,
        optitype_args: String?,
        optitype_args2: Map<String, String>?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        hla_type: file("${prefix}/*.tsv"),
        coverage_plot: file("${prefix}/*.pdf"),
    )

    script:
    def args = optitype_args ?: ''
    def solver = optitype_args2?.solver ? "${optitype_args2.solver}" : 'glpk'
    // GLPK is single threaded only
    def solver_threads = solver == 'glpk' ? '1' : "${task.cpus}"
    def unpaired_weight = optitype_args2?.unpaired_weight ? "${optitype_args2.unpaired_weight}" : '0'
    def use_discordant = optitype_args2?.use_discordant ? "${optitype_args2.use_discordant}" : 'false'
    // Each bam has to be prefixed with `--input`
    def bam_str = bam.join(" --input ")
    prefix = output_prefix ?: id

    """
    touch config.txt

    echo "[mapping]" >> config.ini
    echo "razers3=razers3" >> config.ini
    echo threads="${task.cpus}" >> config.ini

    echo "[ilp]" >> config.ini
    echo "solver=${solver}" >> config.ini
    echo "threads=${solver_threads}" >> config.ini

    echo "[behavior]" >> config.ini
    echo "deletebam=true" >> config.ini
    echo "unpaired_weight=${unpaired_weight}" >> config.ini
    echo "use_discordant=${use_discordant}" >> config.ini

    optitype run --${seq_type} --config config.ini ${args} --prefix "${prefix}" --outdir "${prefix}" --input ${bam_str}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/${prefix}_coverage_plot.pdf
    touch ${prefix}/${prefix}_result.tsv
    """
}
