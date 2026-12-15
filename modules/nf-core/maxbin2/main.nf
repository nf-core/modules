// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MAXBIN2 {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        contigs: Path,
        reads: Path?,
        abund: List<Path>?,
        maxbin2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        binned_fastas: files("*.fasta.gz"),
        summary: file("*.summary"),
        abundance: file("*.abundance", optional: true),
        log: file("*.log.gz"),
        marker_counts: file("*.marker.gz"),
        unbinned_fasta: file("*.noclass.gz"),
        tooshort_fasta: file("*.tooshort.gz"),
        marker_bins: file("*_bin.tar.gz", optional: true),
        marker_genes: file("*_gene.tar.gz", optional: true),
    )

    script:
    def args = maxbin2_args ?: ''
    def prefix = output_prefix ?: id
    if (reads && abund) {
        error("ERROR: MaxBin2 can only accept one of `reads` or `abund`, no both. Check input.")
    }
    def associate_files = ""
    if (reads) {
        associate_files = "-reads ${reads}"
    }
    else if (abund instanceof List) {
        associate_files = (1..abund
            .size())
            .collect { n ->
                def arg_n = n == 1 ? "" : "${n}"
                return "-abund${arg_n} ${abund[n - 1]}"
            }
            .join(" ")
    }
    else {
        associate_files = "-abund ${abund}"
    }
    """
    mkdir input/ && mv ${contigs} input/
    run_MaxBin.pl \\
        -contig input/${contigs} \\
        ${associate_files} \\
        -thread ${task.cpus} \\
        ${args} \\
        -out ${prefix}

    gzip *.fasta *.noclass *.tooshort *log *.marker
    """

    stub:
    def prefix = output_prefix ?: id
    if (reads && abund) {
        error("ERROR: MaxBin2 can only accept one of `reads` or `abund`, no both. Check input.")
    }
    """
    echo "" | gzip > ${prefix}.log.gz
    echo "" | gzip > ${prefix}.marker.gz
    echo "" | gzip > ${prefix}.marker_of_each_bin.gz
    echo "" | gzip > ${prefix}.noclass.gz
    touch ${prefix}.summary
    echo "" | gzip > ${prefix}.tooshort.gz
    echo "" | gzip > ${prefix}.001.fasta.gz
    """
}
