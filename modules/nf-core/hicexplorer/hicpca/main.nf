// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HICEXPLORER_HICPCA {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        matrix: Path,
        hicexplorer_hicpca_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: files("${prefix}_*"),
        pca1: file("${prefix}_pca1.${format}"),
        pca2: file("${prefix}_pca2.${format}")
    )

    script:
    def arglist = (hicexplorer_hicpca_args ?: '').tokenize()
    prefix = output_prefix ?: id
    def idx_long = arglist.indexOf('--format')
    def idx_short = arglist.indexOf('-f')
    def idx = idx_long < 0 ? idx_short : (idx_short < 0 ? idx_long : Math.min(idx_long, idx_short))
    format = 'bigwig'
    if (idx >= 0) {
        format = arglist[idx + 1]
        def drop = [idx, idx + 1]
        arglist = (0..<arglist.size()).findAll { i -> i !in drop }.collect { i -> arglist[i] }.toList()
    }
    idx = arglist.indexOf('--whichEigenvectors')
    def eigenvectors = '1 2'
    if (idx >= 0) {
        eigenvectors = arglist[idx + 1]
        def drop = [idx, idx + 1]
        arglist = (0..<arglist.size()).findAll { i -> i !in drop }.collect { i -> arglist[i] }.toList()
    }
    def outfilenames = eigenvectors.tokenize().collect { value -> "${prefix}_pca${value}.${format}" }.join(' ')
    def args = arglist.join(' ')
    """
    hicPCA \\
        -m ${matrix} \\
        ${args} \\
        --format ${format} \\
        --whichEigenvectors ${eigenvectors} \\
        --outputFileName ${outfilenames}
    """

    stub:
    def arglist = (hicexplorer_hicpca_args ?: '').tokenize()
    prefix = output_prefix ?: id
    def idx_long = arglist.indexOf('--format')
    def idx_short = arglist.indexOf('-f')
    def idx = idx_long < 0 ? idx_short : (idx_short < 0 ? idx_long : Math.min(idx_long, idx_short))
    format = 'bigwig'
    if (idx >= 0) {
        format = arglist[idx + 1]
    }
    """
    touch ${prefix}_pca1.${format}
    touch ${prefix}_pca2.${format}
    """

}
