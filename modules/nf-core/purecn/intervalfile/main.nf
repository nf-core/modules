// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PURECN_INTERVALFILE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        target_bed: Path,
        fasta: Path,
        genome: String,
        purecn_intervalfile_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
        // Only produced if --export is used
        bed: file("*.bed", optional: true),
    )

    script:
    def args = purecn_intervalfile_args ?: ''
    def prefix = output_prefix ?: id

    """
    library_path=\$(Rscript -e 'cat(.libPaths(), sep = "\\n")')
    Rscript "\$library_path"/PureCN/extdata/IntervalFile.R \\
        --in-file ${target_bed} \\
        --fasta ${fasta} \\
        --out-file ${prefix}.txt \\
        --genome ${genome} \\
        ${args}

    """

    stub:

    def args = purecn_intervalfile_args ?: ''
    def prefix = output_prefix ?: id
    def bed = args.contains("--export") ? "touch ${prefix}.bed" : ""

    """
    touch ${prefix}.txt
    ${bed}
    """
}
