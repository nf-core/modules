// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRNASCANSE {
    tag id
    label "process_medium"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        write_stats: Boolean,
        write_fasta: Boolean,
        write_gff: Boolean,
        write_bed: Boolean,
        trnascanse_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
        log: file("*.log"),
        stats: file("*.stats"),
        fasta: file("*.fasta", optional: true),
        gff: file("*.gff", optional: true),
        bed: file("*.bed", optional: true),
    )

    script:
    def args = trnascanse_args ?: ''
    def prefix = output_prefix ?: id
    def input = "${fasta}".replaceFirst(/\.gz$/, '')
    def unzip = fasta.extension == "gz" ? "gunzip -c ${fasta} > ${input}" : ""
    def cleanup = fasta.extension == "gz" ? "rm ${input}" : ""
    def stats_output = write_stats ? "--stats ${prefix}.stats" : ""
    def fasta_output = write_fasta ? "--fasta ${prefix}.fasta" : ""
    def gff_output = write_gff ? "--gff ${prefix}.gff" : ""
    def bed_output = write_bed ? "--bed ${prefix}.bed" : ""
    """
    ${unzip}

    ## larger genomes can fill up the limited temp space in the singularity container
    ## expected location of the default config file is with the exectuable
    ## copy this and modify to use the working dir as the temp directory
    conf=\$(which tRNAscan-SE).conf
    cp \${conf} trnascan.conf
    sed -i s#/tmp#.#g trnascan.conf

    tRNAscan-SE \\
        --thread ${task.cpus} \\
        -c trnascan.conf \\
        ${args} \\
        -o ${prefix}.tsv \\
        -l ${prefix}.log \\
        ${stats_output} \\
        ${fasta_output} \\
        ${gff_output} \\
        ${bed_output} \\
        ${input}

    find . -name "*.fasta" -exec gzip {} \\;

    ${cleanup}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    touch ${prefix}.log
    touch ${prefix}.stats
    echo "" | gzip > ${prefix}.fasta.gz
    touch ${prefix}.gff
    touch ${prefix}.bed
    """
}
