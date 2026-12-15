// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MACREL_CONTIGS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        macrel_contigs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        smorfs: file("*/*.smorfs.faa.gz"),
        all_orfs: file("*/*.all_orfs.faa.gz"),
        amp_prediction: file("*/*.prediction.gz"),
        readme_file: file("*/*.md"),
        log_file: file("*/*_log.txt"),
    )

    script:
    def args = macrel_contigs_args ?: ''
    def prefix = output_prefix ?: id
    """
    macrel contigs \\
        ${args} \\
        --fasta ${fasta} \\
        --output ${prefix}/ \\
        --tag ${prefix} \\
        --log-file ${prefix}/${prefix}_log.txt \\
        --threads ${task.cpus}

    gzip --no-name ${prefix}/*.faa
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir ${prefix}

    touch ${prefix}/${prefix}_log.txt
    echo "" | gzip > ${prefix}/${prefix}.smorfs.faa.gz
    echo "" | gzip > ${prefix}/${prefix}.all_orfs.faa.gz
    echo "" | gzip > ${prefix}/${prefix}.prediction.gz
    touch ${prefix}/${prefix}.md
    """
}
