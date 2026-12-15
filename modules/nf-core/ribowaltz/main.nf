// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RIBOWALTZ {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        gtf: Path,
        fasta: Path,
        ribowaltz_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/ribowaltz.r", checkIfExists: true), 'ribowaltz.r'

    output:
    record(
        id: id,
        best_offset: file("*.best_offset.txt", optional: true),
        offset: file("*.psite_offset.tsv{,.gz}", optional: true),
        offset_plot: file("offset_plot/*", optional: true),
        psites: file("*.psite.tsv{,.gz}", optional: true),
        codon_coverage_rpf: file("*.codon_coverage_rpf.tsv{,.gz}", optional: true),
        codon_coverage_psite: file("*.codon_coverage_psite.tsv{,.gz}", optional: true),
        cds_coverage: file("*.cds_coverage_psite.tsv{,.gz}", optional: true),
        cds_window_coverage: file("*nt_coverage_psite.tsv{,.gz}", optional: true),
        ribowaltz_qc: files("ribowaltz_qc/*.pdf", optional: true),
        ribowaltz_qc_data: files("ribowaltz_qc/*.tsv", optional: true),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./ribowaltz.r '${prefix}' '${task.cpus}' '${bam.name}' '${gtf.name}' '${fasta.name}' '${ribowaltz_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.best_offset.txt
    touch ${prefix}.psite_offset.tsv
    touch ${prefix}.psite.tsv
    touch ${prefix}.codon_coverage_rpf.tsv
    touch ${prefix}.codon_coverage_psite.tsv
    touch ${prefix}.cds_coverage_psite.tsv
    mkdir -p offset_plot/${prefix} && touch offset_plot/${prefix}/29.pdf
    mkdir -p ribowaltz_qc && touch ribowaltz_qc/${prefix}.metaprofile_psite.pdf
    touch ribowaltz_qc/${prefix}.psite_region.tsv
    touch ribowaltz_qc/${prefix}.frames.tsv
    touch ribowaltz_qc/${prefix}.frames_stratified.tsv
    """
}
