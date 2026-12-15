// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RNAQUAST {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        reference: Path?,
        gtf: Path?,
        rnaquast_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file(prefix, type: 'dir'),
    )

    script:
    def args = rnaquast_args ?: ''
    prefix = output_prefix ?: id
    def reference_opt = reference ? "--reference ${reference}" : ''
    def gtf_opt = gtf ? "--gtf ${gtf}" : ''
    """
    # The gmap launcher exits 255 if any PATH entry is unreadable, e.g. /root/.pixi/bin when running as non-root
    export PATH=\$(echo "\$PATH" | tr ':' '\\n' | grep -v '^/root/' | paste -sd: -)

    rnaQUAST.py \\
        ${args} \\
        --threads ${task.cpus} \\
        --transcripts ${fasta} \\
        ${reference_opt} \\
        ${gtf_opt} \\
        -o ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    touch ${prefix}/rnaQUAST.log
    """
}
