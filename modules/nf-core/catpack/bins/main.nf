// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CATPACK_BINS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bins: Set<Path>,
        database: Path,
        taxonomy: Path,
        proteins: Path?,
        diamond_table: Path?,
        bin_suffix: String,
        catpack_bins_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bins, 'bins/*'

    output:
    record(
        id: id,
        orf2lca: file("*.ORF2LCA.txt"),
        bin2classification: file("*.bin2classification.txt"),
        log: file("*.log"),
        diamond: file("*.diamond", optional: true),
        faa: file("*.predicted_proteins.faa", optional: true),
        gff: file("*.gff", optional: true),
    )

    script:
    def args = catpack_bins_args ?: ''
    def prefix = output_prefix ?: id
    def premade_proteins = proteins ? "-p ${proteins}" : ''
    def premade_table = diamond_table ? "-d ${diamond_table}" : ''
    // CAT_pack does not support gzipped input. If bin_suffix ends in .gz,
    // decompress the bins and strip .gz off the suffix passed to CAT_pack.
    def is_compressed = bin_suffix.endsWith('.gz')
    def cat_suffix = is_compressed ? bin_suffix.replaceFirst(/\.gz$/, '') : bin_suffix
    def bins_dir = is_compressed ? 'input_bins' : 'bins'
    """
    if ${is_compressed}; then
        mkdir input_bins
        for f in bins/*${bin_suffix}; do
            gunzip -c "\$f" > "input_bins/\$(basename "\$f" .gz)"
        done
    fi

    CAT_pack bins \\
        -n ${task.cpus} \\
        -b ${bins_dir}/ \\
        -d ${database} \\
        -t ${taxonomy} \\
        -s ${cat_suffix} \\
        ${premade_proteins} \\
        ${premade_table} \\
        -o ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.ORF2LCA.txt
    touch ${prefix}.bin2classification.txt
    touch ${prefix}.log
    touch ${prefix}.diamond
    touch ${prefix}.predicted_proteins.faa
    touch ${prefix}.predicted_proteins.gff
    """
}
