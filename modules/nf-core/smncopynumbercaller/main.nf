// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SMNCOPYNUMBERCALLER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        bai: List<Path>,
        fasta: Path?,
        fai: Path?,
        smncopynumbercaller_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        smncopynumber: file("out/*.tsv"),
        run_metrics: file("out/*.json"),
    )

    script:
    def args = smncopynumbercaller_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--reference ${fasta}" : ''
    """
    echo ${bam.join(' ')} | tr ' ' '
    ' > manifest.txt
    smn_caller.py \\
        ${args} \\
        ${reference} \\
        --manifest manifest.txt \\
        --prefix ${prefix} \\
        --outDir "out" \\
        --threads ${task.cpus}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir out
    touch out/${prefix}.tsv
    touch out/${prefix}.json
    """
}
