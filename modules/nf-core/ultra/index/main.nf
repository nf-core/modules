// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ULTRA_INDEX {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gtf: Path,
        ultra_index_args: String?
    )

    output:
    record(
        id: id,
        database: file("*.db"),
        pickle: files("*.pickle"),
    )

    script:
    def args = ultra_index_args ?: ''
    """
    uLTRA \\
        index \\
        ${args} \\
        ${fasta} \\
        ${gtf} \\
        ./
    """

    stub:
    """
    touch database.db
    touch all_splice_pairs_annotations.pickle
    touch all_splice_sites_annotations.pickle
    touch chr_to_id.pickle
    touch exon_choordinates_to_id.pickle
    touch flank_choordinates.pickle
    touch gene_to_small_segments.pickle
    touch id_to_chr.pickle
    touch max_intron_chr.pickle
    touch parts_to_segments.pickle
    touch ref_exon_sequences.pickle
    touch ref_flank_sequences.pickle
    touch ref_part_sequences.pickle
    touch ref_segment_sequences.pickle
    touch refs_id_lengths.pickle
    touch refs_lengths.pickle
    touch segment_id_to_choordinates.pickle
    touch segment_to_gene.pickle
    touch segment_to_ref.pickle
    touch splices_to_transcripts.pickle
    touch transcripts_to_splices.pickle
    """
}
