// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MOBSUITE_RECON {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        mobsuite_recon_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        chromosome: file("results/chromosome.fasta"),
        contig_report: file("results/contig_report.txt"),
        plasmids: files("results/plasmid_*.fasta", optional: true),
        mobtyper_results: file("results/mobtyper_results.txt", optional: true),
    )

    script:
    def args = mobsuite_recon_args ?: ''
    def prefix = output_prefix ?: id
    def is_compressed = fasta.name.endsWith(".gz") ? true : false
    def fasta_name = fasta.name.replace(".gz", "")
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    mob_recon \\
        --infile ${fasta_name} \\
        ${args} \\
        --num_threads ${task.cpus} \\
        --outdir results \\
        --sample_id ${prefix}
    """

    stub:
    """
    mkdir -p results

    touch results/chromosome.fasta
    touch results/contig_report.txt
    """
}
