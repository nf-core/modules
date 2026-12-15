// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TD2_PREDICT {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        orfs_dir: Path,
        td2_predict_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs orfs_dir, 'orfs'

    output:
    record(
        id: id,
        bed: file("*.TD2.bed"),
        cds: file("*.TD2.cds"),
        pep: file("*.TD2.pep"),
        gff3: file("*.TD2.gff3"),
    )

    script:
    def args = td2_predict_args ?: ''

    """
    TD2.Predict \\
        -t ${fasta} \\
        -O ${orfs_dir} \\
        --all-good \\
        --complete-orfs-only \\
        --verbose \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    touch ${prefix}.TD2.bed
    touch ${prefix}.TD2.cds
    touch ${prefix}.TD2.pep
    touch ${prefix}.TD2.gff3
    """
}
