// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DASTOOL_DASTOOL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        contigs: Path,
        bins: List<Path>,
        proteins: Path?,
        db_directory: Path?,
        dastool_dastool_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        log: file("*.log"),
        summary: file("*_summary.tsv", optional: true),
        contig2bin: file("*_DASTool_contig2bin.tsv", optional: true),
        eval: file("*.eval", optional: true),
        bins: file("*_DASTool_bins/*.fa", optional: true),
        pdfs: file("*.pdf", optional: true),
        candidates_faa: file("*.candidates.faa", optional: true),
        fasta_proteins: file("*_proteins.faa", optional: true),
        fasta_archaea_scg: file("*.archaea.scg", optional: true),
        fasta_bacteria_scg: file("*.bacteria.scg", optional: true),
        b6: files("*.b6", optional: true),
        seqlength: file("*.seqlength", optional: true),
    )

    script:
    def args = dastool_dastool_args ?: ''
    def prefix = output_prefix ?: id
    def bin_list = bins.join(",")
    def db_dir = db_directory ? "--db_directory ${db_directory}" : ""
    def clean_contigs = contigs.name.replaceFirst(/\.gz/, '')
    def decompress_contigs = contigs.name == clean_contigs ? "" : "gunzip -q -f ${contigs}"
    def clean_proteins = proteins ? proteins.name.replaceFirst(/\.gz/, '') : ""
    def decompress_proteins = proteins && (proteins.name != clean_proteins) ? "gunzip -f ${proteins}" : ""
    def proteins_pred = proteins ? "-p ${clean_proteins}" : ""
    """
    ${decompress_proteins}
    ${decompress_contigs}

    DAS_Tool \\
        ${args} \\
        ${proteins_pred} \\
        ${db_dir} \\
        -t ${task.cpus} \\
        -i ${bin_list} \\
        -c ${clean_contigs} \\
        -o ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_DASTool.log
    touch ${prefix}_DASTool_summary.tsv
    touch ${prefix}_DASTool_contig2bin.tsv
    touch ${prefix}_allBins.eval
    touch ${prefix}_proteins.faa.scg.candidates.faa
    touch ${prefix}_proteins.faa
    touch ${prefix}_proteins.faa.archaea.scg
    touch ${prefix}_proteins.faa.bacteria.scg
    touch ${prefix}_proteins.faa.findSCG.b6
    touch ${prefix}.seqlength
    mkdir ${prefix}_DASTool_bins
    touch ${prefix}_DASTool_bins/${prefix}.1.fa
    """
}
