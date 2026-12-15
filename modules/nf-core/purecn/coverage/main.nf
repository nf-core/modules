// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PURECN_COVERAGE {
    tag id
    label 'process_low'
    stageInMode "link"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        intervals: Path,
        purecn_coverage_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: files("*.txt.gz"),
        //Not generated when --skip-gc-norm is set
        png: file("*.png", optional: true),
        loess_qc_txt: file("*_loess_qc.txt", optional: true),
        loess_txt: file("*_loess.txt.gz", optional: true),
    )

    script:
    def args = purecn_coverage_args ?: ''
    if (task.stageInMode != 'link') {
        error("purecn/coverage can not handle staging files with symlinks. Please change the stageInmode option to 'Link'")
    }

    """
    library_path=\$(Rscript -e 'cat(.libPaths(), sep = "\\n")')
    Rscript "\$library_path"/PureCN/extdata/Coverage.R \\
        --out-dir ./ \\
        --bam ${bam} \\
        --bai ${bai} \\
        --intervals ${intervals} \\
        ${args}

    """

    stub:
    def args = purecn_coverage_args ?: ''
    def prefix = output_prefix ?: id
    def png = args.contains("--skip-gc-norm") ? "" : "touch ${prefix}.png"
    def loess_qc_txt = args.contains("--skip-gc-norm") ? "" : "touch ${prefix}_loess_qc.txt"
    def loess_txt = args.contains("--skip-gc-norm") ? "" : "echo \"\" | gzip > ${prefix}_loess.txt.gz"
    if (task.stageInMode != 'link') {
        error("purecn/coverage can not handle staging files with symlinks. Please change the stageInmode option to 'Link'")
    }

    """
    echo "" | gzip > ${prefix}.txt.gz
    touch ${prefix}.bed
    ${png}
    ${loess_qc_txt}
    ${loess_txt}

    """
}
