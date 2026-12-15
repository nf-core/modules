// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ISESCAN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        isescan_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sum: file("${prefix}.sum"),
        tsv: file("${prefix}.tsv"),
        gff: file("${prefix}.gff"),
        is_fna: file("${prefix}.is.fna"),
        orf_fna: file("${prefix}.orf.fna"),
        orf_faa: file("${prefix}.orf.faa"),
    )

    script:
    def args = isescan_args ?: ''
    prefix = output_prefix ?: id
    """
    # ISEScan needs an uncompressed FASTA and writes its results to <output>/<parent dir>/<file name>.*
    mkdir -p input
    gzip -cdf ${fasta} > input/${prefix}.fna

    isescan.py \\
        ${args} \\
        --seqfile input/${prefix}.fna \\
        --output results \\
        --nthread ${task.cpus}

    # ISEScan names the subfolder after the parent dir of --seqfile, i.e. results/input/${prefix}.fna.*
    # Rename them to <prefix>.<ext>
    for f in results/input/${prefix}.fna.*; do
        [ -e "\$f" ] || continue
        mv "\$f" "${prefix}.\${f##*.fna.}"
    done

    # ISEScan writes all result files when it finds IS elements and none otherwise:
    # create empty files in that case so every output is always emitted
    for ext in sum tsv gff is.fna orf.fna orf.faa; do
        [ -e "${prefix}.\$ext" ] || touch "${prefix}.\$ext"
    done
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.sum
    touch ${prefix}.tsv
    touch ${prefix}.gff
    touch ${prefix}.is.fna
    touch ${prefix}.orf.fna
    touch ${prefix}.orf.faa
    """
}
