// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KALLISTOBUSTOOLS_REF {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gtf: Path,
        workflow_mode: String
    )

    output:
    record(
        id: id,
        index: file("kb_ref_out.idx"),
        t2g: file("t2g.txt"),
        cdna: file("cdna.fa"),
        intron: file("intron.fa", optional: true),
        cdna_t2c: file("cdna_t2c.txt", optional: true),
        intron_t2c: file("intron_t2c.txt", optional: true),
    )

    script:
    if (workflow_mode == "standard") {
        """
        kb \\
            ref \\
            -i kb_ref_out.idx \\
            -g t2g.txt \\
            -f1 cdna.fa \\
            --workflow ${workflow_mode} \\
            ${fasta} \\
            ${gtf}
        """
    }
    else {
        """
        kb \\
            ref \\
            -i kb_ref_out.idx \\
            -g t2g.txt \\
            -f1 cdna.fa \\
            -f2 intron.fa \\
            -c1 cdna_t2c.txt \\
            -c2 intron_t2c.txt \\
            --workflow ${workflow_mode} \\
            ${fasta} \\
            ${gtf}
        """
    }

    stub:
    if (workflow_mode == "standard") {
        """
        touch kb_ref_out.idx t2g.txt cdna.fa
        """
    }
    else {
        """
        touch kb_ref_out.idx t2g.txt cdna.fa
        touch intron.fa cdna_t2c.txt intron_t2c.txt
        """
    }
}
