// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SOURMASH_TAXANNOTATE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gather_results: Path,
        taxonomy: List<Path>,
        sourmash_taxannotate_args: String?
    )

    output:
    record(
        id: id,
        result: file("*.with-lineages.csv.gz"),
    )

    script:
    def args = sourmash_taxannotate_args ?: ''
    """
    sourmash \\
        tax annotate \
        ${args} \\
        --gather-csv ${gather_results} \\
        --taxonomy ${taxonomy.join(' ')} \\
        --output-dir "."

    ## Compress output
    gzip --no-name *.with-lineages.csv
    """

    stub:
    """
    echo "" | gzip > test.with-lineages.csv.gz
    """
}
