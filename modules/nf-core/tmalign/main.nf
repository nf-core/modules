nextflow.enable.types = true

process TMALIGN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        structures: List<Path>,
        reference: Path,
        tmalign_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs structures, 'structures/*'
    stageAs reference, 'reference/*'

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = tmalign_args ?: ''
    def prefix = output_prefix ?: id
    """
    ls structures/ > structures.list

    # -dir1 aligns every listed structure against the reference in one run;
    # -outfmt 2 is TM-align's own tabular output. The trailing CPU-time
    # comment is dropped so the table is reproducible.
    TMalign \\
        -dir1 structures/ structures.list \\
        ${reference} \\
        -outfmt 2 \\
        ${args} \\
        | sed '/^#Total CPU time/d' \\
        > ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
