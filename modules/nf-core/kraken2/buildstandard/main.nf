// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KRAKEN2_BUILDSTANDARD {
    label 'process_high'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cleaning: Boolean,
        kraken2_buildstandard_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db: file(prefix, type: 'dir'),
    )

    script:
    def args = kraken2_buildstandard_args ?: ''
    prefix = output_prefix ?: "kraken2_standard_db"
    def runclean = cleaning ? "kraken2-build --clean --db \"${prefix}\"" : ""
    """
    kraken2-build \\
        --standard \\
        ${args} \\
        --threads ${task.cpus} \\
        --db "${prefix}"

    ${runclean}
    """

    stub:
    prefix = output_prefix ?: "kraken2_standard_db"
    if (cleaning) {
        """
        mkdir -p "${prefix}"
        touch "${prefix}"/{hash,opts,taxo}.k2d
        """
    }
    else {
        """
        mkdir -p "${prefix}"/library/{archaea,bacteria,viral,plasmid,human,UniVec_Core} "${prefix}"/taxonomy
        touch "${prefix}"/{hash,opts,taxo}.k2d
        touch "${prefix}"/library/{archaea,bacteria,viral,plasmid,human,UniVec_Core}/library.fna
        touch "${prefix}"/taxonomy/{names,nodes}.dmp "${prefix}"/seqid2taxid.map
        """
    }
}
