// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VSEARCH_USEARCHGLOBAL {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        queryfasta: Path,
        db: Path,
        idcutoff: String,
        outoption: String,
        user_columns: String?,
        vsearch_usearchglobal_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        aln: file("*.aln", optional: true),
        biom: file("*.biom", optional: true),
        lca: file("*.lca", optional: true),
        mothur: file("*.mothur", optional: true),
        otu: file("*.otu", optional: true),
        sam: file("*.sam", optional: true),
        tsv: file("*.tsv", optional: true),
        txt: file("*.txt", optional: true),
        uc: file("*.uc", optional: true),
    )

    script:
    def args = vsearch_usearchglobal_args ?: ''
    def prefix = output_prefix ?: id
    def columns = user_columns ? "--userfields ${user_columns}" : ''
    if (outoption == "alnout") {
        outfmt = "--alnout"
        out_ext = 'aln'
    }
    else if (outoption == "biomout") {
        outfmt = "--biomout"
        out_ext = 'biom'
    }
    else if (outoption == "blast6out") {
        outfmt = "--blast6out"
        out_ext = 'txt'
    }
    else if (outoption == "mothur_shared_out") {
        outfmt = "--mothur_shared_out"
        out_ext = 'mothur'
    }
    else if (outoption == "otutabout") {
        outfmt = "--otutabout"
        out_ext = 'otu'
    }
    else if (outoption == "samout") {
        outfmt = "--samout"
        out_ext = 'sam'
    }
    else if (outoption == "uc") {
        outfmt = "--uc"
        out_ext = 'uc'
    }
    else if (outoption == "userout") {
        outfmt = "--userout"
        out_ext = 'tsv'
    }
    else if (outoption == "lcaout") {
        outfmt = "--lcaout"
        out_ext = 'lca'
    }
    else {
        outfmt = "--alnout"
        out_ext = 'aln'
        log.warn("Unknown output file format provided (${outoption}): selecting pairwise alignments (alnout)")
    }
    """
    vsearch \\
        --usearch_global ${queryfasta} \\
        --db ${db} \\
        --id ${idcutoff} \\
        --threads ${task.cpus} \\
        ${args} \\
        ${columns} \\
        ${outfmt} ${prefix}.${out_ext}
    """

    stub:
    def prefix = output_prefix ?: id
    out_ext = outoption == "alnout"
        ? 'aln'
        : outoption == "biomout"
            ? 'biom'
            : outoption == "blast6out"
                ? 'txt'
                : outoption == "mothur_shared_out"
                    ? 'mothur'
                    : outoption == "otutabout"
                        ? 'otu'
                        : outoption == "samout"
                            ? 'sam'
                            : outoption == "uc"
                                ? 'uc'
                                : outoption == "userout"
                                    ? 'tsv'
                                    : outoption == "lcaout"
                                        ? 'lca'
                                        : 'aln'
    """
    touch ${prefix}.${out_ext}
    """
}
