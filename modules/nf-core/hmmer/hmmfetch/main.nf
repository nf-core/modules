// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMER_HMMFETCH {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:

    // The module can be called with either a key, a file containing keys or neither.
    // In the latter case, the hmm database will be indexed and an index but no output
    // hmm will be produced.
    // Only used to stage the index from a previous run
    record(
        id: String,
        hmm: Path,
        keyfile: Path?,
        index: Path?,
        key: String?,
        hmmer_hmmfetch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        hmm: file("*.hmm", optional: true),
        index: file("*.ssi", optional: true),
    )

    script:
    def args = hmmer_hmmfetch_args ?: ''
    def prefix = output_prefix ?: id
    def keyarg = key ?: ''
    def kfopt = keyfile ? '-f' : ''
    def kfarg = keyfile?.name ?: ''
    def index_opt = !key && !keyfile ? '--index' : ''
    def outfile = !key && !keyfile ? '' : "> ${prefix}.hmm"

    """
    hmmfetch \\
        ${kfopt} \\
        ${index_opt} \\
        ${args} \\
        ${hmm} \\
        ${keyarg} \\
        ${kfarg} \\
        ${outfile}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.hmm
    """
}
