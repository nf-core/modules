// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEXSEQ_PREPAREANNOTATION {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: Path,
        random_seed: String?,
        dexseq_prepareannotation_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff: file("*.gff"),
    )

    script:
    def args = dexseq_prepareannotation_args ?: ''
    def prefix = output_prefix ?: id
    // The script iterates over Python sets, so the order of the aggregate gene IDs and of the
    // transcripts attribute depends on the Python hash seed. The order under a given seed also
    // depends on the Python version, which is pinned in environment.yml.
    def seed_env = random_seed == null ? '' : "PYTHONHASHSEED=${random_seed}"
    // The script ships with the DEXSeq R package and is not on the PATH.
    """
    dexseq_scripts=\$(Rscript -e 'cat(system.file("python_scripts", package = "DEXSeq"))')

    ${seed_env} python \${dexseq_scripts}/dexseq_prepare_annotation.py \\
        ${args} \\
        ${gtf} \\
        ${prefix}.gff
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gff
    """
}
