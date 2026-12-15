// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPTMHMM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        deeptmhmm_args: String?
    )

    output:
    record(
        id: id,
        gff3: file("biolib_results/TMRs.gff3"),
        line3: file("biolib_results/predicted_topologies.3line"),
        md: file("biolib_results/deeptmhmm_results.md"),
        csv: files("biolib_results/*_probs.csv", optional: true),
        png: file("biolib_results/plot.png", optional: true)
    )

    script:
    def args = deeptmhmm_args ?: ''
    def is_compressed = fasta.name.endsWith(".gz")
    def fasta_name = fasta.name.replace(".gz", "")

    """
    export XDG_CACHE_HOME=/tmp/.cache
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    biolib \\
        run \\
        DTU/DeepTMHMM \\
        --fasta ${fasta_name} \\
        ${args}
    """

    stub:
    """
    mkdir biolib_results
    touch biolib_results/TMRs.gff3
    touch biolib_results/predicted_topologies.3line
    touch biolib_results/deeptmhmm_results.md
    touch biolib_results/MX_probs.csv
    touch biolib_results/plot.png
    """
}
