// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BLAST_BLASTDBCMD {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        entry_batch: Path?,
        db: Path,
        entry: String?,
        blast_blastdbcmd_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta", optional: true),
        text: file("*.txt", optional: true)
    )

    script:
    def args = blast_blastdbcmd_args ?: ''
    def prefix = output_prefix ?: id
    if (!((!entry && entry_batch) || (entry && !entry_batch))) {
        error("ERROR: You must use either entry or entry_batch, not both at the same time")
    }
    def input = ''
    if (entry) {
        input = "-entry ${entry}"
    } else {
        input = "-entry_batch ${entry_batch}"
    }
    def extension  = args.contains("-outfmt") && !args.contains("-outfmt %f") ? "txt" : "fasta"
    """
    DB=`find -L ./ -name "*.nto" | sed 's/\\.nto\$//'`
    if test -z "\$DB"
    then
        DB=`find -L ./ -name "*.pto" | sed 's/\\.pto\$//'`
    fi

    blastdbcmd \\
        -db \$DB \\
        ${args} \\
        -out ${prefix}.${extension} \\
        ${input}

    """

    stub:
    def args = blast_blastdbcmd_args ?: ''
    def prefix = output_prefix ?: id
    def extension  = args.contains("-outfmt") && !args.contains("-outfmt %f") ? "txt" : "fasta"
    """
    touch ${prefix}.${extension}

    """
}
