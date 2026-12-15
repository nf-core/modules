// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VSEARCH_CLUSTER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        vsearch_cluster_args: String?,
        vsearch_cluster_args2: String?,
        vsearch_cluster_args3: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        aln: file("*.aln.gz", optional: true),
        biom: file("*.biom.gz", optional: true),
        mothur: file("*.mothur.tsv.gz", optional: true),
        otu: file("*.otu.tsv.gz", optional: true),
        bam: file("*.bam", optional: true),
        out: file("*.out.tsv.gz", optional: true),
        blast: file("*.blast.tsv.gz", optional: true),
        uc: file("*.uc.tsv.gz", optional: true),
        centroids: file("*.centroids.fasta.gz", optional: true),
        clusters: files("*.clusters.fasta*.gz", optional: true),
        profile: file("*.profile.txt.gz", optional: true),
        msa: file("*.msa.fasta.gz", optional: true),
    )

    script:
    def args = vsearch_cluster_args ?: ''
    def args2 = vsearch_cluster_args2 ?: ''
    def args3 = vsearch_cluster_args3 ?: ''
    def prefix = output_prefix ?: id

    if (!args2.contains("--cluster_fast") && !args2.contains("--cluster_size") && !args2.contains("--cluster_smallmem") && !args2.contains("--cluster_unoise")) {
        error("Unknown clustering option provided (${args2})")
    }
    def out_ext = args3.contains("--alnout")
        ? "aln"
        : args3.contains("--biomout")
            ? "biom"
            : args3.contains("--blast6out")
                ? "blast.tsv"
                : args3.contains("--centroids")
                    ? "centroids.fasta"
                    : args3.contains("--clusters")
                        ? "clusters.fasta"
                        : args3.contains("--mothur_shared_out")
                            ? "mothur.tsv"
                            : args3.contains("--msaout")
                                ? "msa.fasta"
                                : args3.contains("--otutabout")
                                    ? "otu.tsv"
                                    : args3.contains("--profile")
                                        ? "profile.txt"
                                        : args3.contains("--samout")
                                            ? "sam"
                                            : args3.contains("--uc")
                                                ? "uc.tsv"
                                                : args3.contains("--userout")
                                                    ? "out.tsv"
                                                    : ""
    if (out_ext == "") {
        error("Unknown output file format provided (${args3})")
    }
    """
    vsearch \\
        ${args2} ${fasta} \\
        ${args3} ${prefix}.${out_ext} \\
        --threads ${task.cpus} \\
        ${args}

    if [[ ${args3} == "--clusters" ]]
    then
        find . -type f -name \"${prefix}.${out_ext}*[0-9]\" | xargs gzip -n
    elif [[ ${args3} != "--samout" ]]
    then
        gzip -n ${prefix}.${out_ext}
    else
        # samtools needs an uncompressed (or bgzipped) reference to build @SQ lines
        gzip -cdf ${fasta} > ${prefix}.reference
        samtools view -T ${prefix}.reference -S -b ${prefix}.${out_ext} > ${prefix}.bam
    fi
    """

    stub:
    def args2 = vsearch_cluster_args2 ?: ''
    def args3 = vsearch_cluster_args3 ?: ''
    def prefix = output_prefix ?: id

    if (!args2.contains("--cluster_fast") && !args2.contains("--cluster_size") && !args2.contains("--cluster_smallmem") && !args2.contains("--cluster_unoise")) {
        error("Unknown clustering option provided (${args2})")
    }
    def out_ext = args3.contains("--alnout")
        ? "aln.gz"
        : args3.contains("--biomout")
            ? "biom.gz"
            : args3.contains("--blast6out")
                ? "blast.tsv.gz"
                : args3.contains("--centroids")
                    ? "centroids.fasta.gz"
                    : args3.contains("--clusters")
                        ? "clusters.fasta.gz"
                        : args3.contains("--mothur_shared_out")
                            ? "mothur.tsv.gz"
                            : args3.contains("--msaout")
                                ? "msa.fasta.gz"
                                : args3.contains("--otutabout")
                                    ? "otu.tsv.gz"
                                    : args3.contains("--profile")
                                        ? "profile.txt.gz"
                                        : args3.contains("--samout")
                                            ? "bam.gz"
                                            : args3.contains("--uc")
                                                ? "uc.tsv.gz"
                                                : args3.contains("--userout")
                                                    ? "out.tsv.gz"
                                                    : ""
    if (out_ext == "") {
        error("Unknown output file format provided (${args3})")
    }
    def output = "${prefix}.${out_ext}"
    def non_gz_out = args3.contains("--samout") ? "gunzip ${output}" : ""
    """
    echo | gzip > ${output}
    ${non_gz_out}
    """
}
