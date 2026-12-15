// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process INFERNAL_CMSCAN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        cmdb: Path,
        clanin: Path?,
        infernal_cmscan_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt.gz"),
        tbl: file("*.tbl.gz"),
    )

    script:
    def args = infernal_cmscan_args ?: ''
    def prefix = output_prefix ?: id
    // Infernal requires unzipped input files, so gzipped FASTA need to be unzipped
    def fasta_input = "${fasta}".replaceFirst(/\.gz$/, '')
    def gunzip = fasta.extension == "gz" ? "gunzip -c ${fasta} > ${fasta_input}" : ""
    def cleanup = fasta.extension == "gz" ? "rm ${fasta_input}" : ""
    // Infernal requirement: --clanin must accompany --fmt 2 and --tblout
    def clan_opts = clanin ? "--clanin ${clanin} --fmt 2 --oclan" : ""
    def tblout_arg = "--tblout ${prefix}.tbl"
    """
    ${gunzip}

    cmscan \\
        ${args} \\
        --cpu ${task.cpus} \\
        -o ${prefix}.txt \\
        ${tblout_arg} \\
        ${clan_opts} \\
        ${cmdb}/*.cm \\
        ${fasta_input}

    gzip --no-name ${prefix}.txt ${prefix}.tbl

    ${cleanup}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.txt.gz
    echo "" | gzip > ${prefix}.tbl.gz
    """
}
