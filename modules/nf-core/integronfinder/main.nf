// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process INTEGRONFINDER {
    tag id
    label 'process_low'

    containerOptions '-e MPLCONFIGDIR=/tmp/mplconfigdir'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        integronfinder_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gbk: file("*/*.gbk", optional: true),
        integrons: file("*/*.integrons"),
        summary: file("*/*.summary"),
        out: file("*/integron_finder.out"),
    )

    script:
    def args = integronfinder_args ?: ''
    def is_compressed_fasta = fasta.name.endsWith(".gz") ? true : false
    def fasta_name = fasta.name.replace(".gz", "")

    """
    if [ "${is_compressed_fasta}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    integron_finder \\
        ${args} \\
        --cpu ${task.cpus} \\
        ${fasta_name}
    """

    stub:
    def args = integronfinder_args ?: ''
    def prefix = output_prefix ?: id
    def gbk_create = args.contains("--gbk") ? "Results_Integron_Finder_${prefix}/${prefix}.gbk" : ""

    """
    mkdir -p Results_Integron_Finder_${prefix}
    ${gbk_create}
    touch "Results_Integron_Finder_${prefix}/${prefix}.integrons"
    touch "Results_Integron_Finder_${prefix}/${prefix}.summary"
    touch "Results_Integron_Finder_${prefix}/integron_finder.out"
    """
}
