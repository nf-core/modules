// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HELITRONSCANNER_DRAW {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        head: Path,
        tail: Path,
        helitronscanner_draw_args: String?,
        helitronscanner_draw_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        draw: file("*.draw")
    )

    script:
    def args        = helitronscanner_draw_args     ?: ''
    def args2       = helitronscanner_draw_args2    ?: ''
    def prefix      = output_prefix   ?: id
    if ( !task.memory ) { error('[HELITRONSCANNER_DRAW] Available memory not known. Specify process memory requirements to fix this.') }
    def avail_mem   = (task.memory.toGiga()*0.8).intValue()
    """
    # Nextflow changes the container --entrypoint to /bin/bash (container default entrypoint: /usr/local/env-execute)
    # Check for container variable initialisation script and source it.
    if [ -f "/usr/local/env-activate.sh" ]; then
        set +u  # Otherwise, errors out because of various unbound variables
        . "/usr/local/env-activate.sh"
        set -u
    fi

    HelitronScanner \\
        pairends \\
        -Xmx${avail_mem}g \\
        -head_score ${head} \\
        -tail_score ${tail} \\
        -output ${prefix}.pairends \\
        ${args2}

    HelitronScanner \\
        draw \\
        -Xmx${avail_mem}g \\
        -pscore ${prefix}.pairends \\
        -g ${fasta} \\
        -output ${prefix}.draw \\
        ${args}

    mv ${prefix}.draw.hel.fa \\
        ${prefix}.draw
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.draw
    """
}
