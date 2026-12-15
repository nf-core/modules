// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RIBOCODE_PREPARE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gtf: Path,
        ribocode_prepare_args: String?
    )

    output:
    record(
        id: id,
        annotation: file("annotation", type: 'dir'),
    )

    script:
    def args = ribocode_prepare_args ?: ''

    """
    prepare_transcripts \\
        -g ${gtf} \\
        -f ${fasta} \\
        -o annotation \\
        ${args}

    # Pre-build the pyfasta .gdx/.flat sidecars by instantiating RiboCode's own GenomeSeq -
    # so the published annotation is complete and downstream readers don't trigger pyfasta's
    # lazy first-read index write.
    python -c "from RiboCode.prepare_transcripts import GenomeSeq; GenomeSeq('annotation/transcripts_sequence.fa')"
    """

    stub:

    """
    mkdir annotation

    touch annotation/transcripts_cds.txt
    touch annotation/transcripts_sequence.fa
    touch annotation/transcripts_sequence.fa.gdx
    touch annotation/transcripts_sequence.fa.flat
    touch annotation/transcripts.pickle
    """
}
