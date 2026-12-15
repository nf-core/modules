// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ABACAS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        scaffold: Path,
        fasta: Path,
        abacas_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: files("${prefix}.*"),
    )

    script:
    def args = abacas_args ?: ''
    prefix = output_prefix ?: "${id}.abacas"
    """
    abacas.pl \\
        -r ${fasta} \\
        -q ${scaffold} \\
        ${args} \\
        -o ${prefix}

    sort "${prefix}.bin" > "${prefix}.bin.tmp" && mv "${prefix}.bin.tmp" "${prefix}.bin" # Needs to be sorted for consistency
    mv nucmer.delta ${prefix}.nucmer.delta
    mv nucmer.filtered.delta ${prefix}.nucmer.filtered.delta
    mv nucmer.tiling ${prefix}.nucmer.tiling
    mv unused_contigs.out ${prefix}.unused.contigs.out
    """

    stub:
    prefix = output_prefix ?: "${id}.abacas"
    """
    touch ${prefix}.abacas.MULTIFASTA.fa
    touch ${prefix}.abacas.crunch
    touch ${prefix}.abacas.fasta
    touch ${prefix}.abacas.gaps
    touch ${prefix}.abacas.gaps.tab
    touch ${prefix}.abacas.tab

    touch ${prefix}.nucmer.delta
    touch ${prefix}.nucmer.filtered.delta
    touch ${prefix}.nucmer.tiling
    touch ${prefix}.unused.contigs.out

    """
}
