// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SOURMASH_GATHER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        signature: Path,
        database: Path,
        save_unassigned: Boolean,
        save_matches_sig: Boolean,
        save_prefetch: Boolean,
        save_prefetch_csv: Boolean,
        sourmash_gather_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        result: files('*.csv.gz', optional: true),
        unassigned: file('*_unassigned.sig.zip', optional: true),
        matches: file('*_matches.sig.zip', optional: true),
        prefetch: file('*_prefetch.sig.zip', optional: true),
        prefetchcsv: file('*_prefetch.csv.gz', optional: true),
    )

    script:
    def args = sourmash_gather_args ?: ''
    def prefix = output_prefix ?: id
    def unassigned = save_unassigned ? "--output-unassigned ${prefix}_unassigned.sig.zip" : ''
    def matches = save_matches_sig ? "--save-matches ${prefix}_matches.sig.zip" : ''
    def prefetch = save_prefetch ? "--save-prefetch ${prefix}_prefetch.sig.zip" : ''
    def prefetchcsv = save_prefetch_csv ? "--save-prefetch-csv ${prefix}_prefetch.csv.gz" : ''
    """
    sourmash gather \\
        ${args} \\
        --output ${prefix}.csv.gz \\
        ${unassigned} \\
        ${matches} \\
        ${prefetch} \\
        ${prefetchcsv} \\
        ${signature} \\
        ${database}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.csv.gz
    touch ${prefix}_unassigned.sig.zip
    touch ${prefix}_matches.sig.zip
    touch ${prefix}_prefetch.sig.zip
    echo "" | gzip > ${prefix}_prefetch.csv.gz
    """
}
