// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ABRITAMR_RUN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        abritamr_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        matches: file("*.summary_matches.txt"),
        partials: file("*.summary_partials.txt"),
        virulence: file("*.summary_virulence.txt"),
        out: file("*.amrfinder.out"),
        txt: file("*.abritamr.txt", optional: true)
    )

    script:
    def args          = abritamr_run_args ?: ''
    def prefix        = output_prefix ?: id
    def is_compressed = fasta.name.endsWith(".gz") ? true : false
    def fasta_name    = fasta.name.replace(".gz", "")
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    abritamr run \\
        --contigs ${fasta_name} \\
        --prefix ${prefix} \\
        --jobs ${task.cpus} \\
        ${args}

    # Rename output files to prevent name collisions
    mv ${prefix}/summary_matches.txt ${prefix}.summary_matches.txt
    mv ${prefix}/summary_partials.txt ${prefix}.summary_partials.txt
    mv ${prefix}/summary_virulence.txt ${prefix}.summary_virulence.txt
    mv ${prefix}/amrfinder.out ${prefix}.amrfinder.out
    if [ -f results/abritamr.txt ]; then
        # This file is not always present
        mv ${prefix}/abritamr.txt ${prefix}.abritamr.txt
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.summary_matches.txt
    touch ${prefix}.summary_partials.txt
    touch ${prefix}.summary_virulence.txt
    touch ${prefix}.amrfinder.out
    touch ${prefix}.amrfinder.txt
    """
}
