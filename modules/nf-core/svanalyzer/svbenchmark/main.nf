// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVANALYZER_SVBENCHMARK {
    tag id
    label 'process_single'

    //Conda is not supported at the moment: https://github.com/bioconda/bioconda-recipes/issues/37646
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        test: Path,
        test_tbi: Path,
        truth: Path,
        truth_tbi: Path,
        bed: Path?,
        fasta: Path,
        fai: Path,
        svanalyzer_svbenchmark_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fns: file("*.falsenegatives.vcf.gz"),
        fps: file("*.falsepositives.vcf.gz"),
        distances: file("*.distances"),
        log: file("*.log"),
        report: file("*.report"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("SVANALYZER_SVBENCHMARK module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = svanalyzer_svbenchmark_args ?: ''
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: id
    def bed_opt = bed ? "-includebed ${bed}" : ""

    """
    svanalyzer \\
        benchmark \\
        ${args} \\
        --ref ${fasta} \\
        --test ${test} \\
        --truth ${truth} \\
        --prefix ${prefix} \\
        ${bed_opt}

    bgzip ${args2} --threads ${task.cpus} -c ${prefix}.falsenegatives.vcf > ${prefix}.falsenegatives.vcf.gz
    bgzip ${args2} --threads ${task.cpus} -c ${prefix}.falsepositives.vcf > ${prefix}.falsepositives.vcf.gz
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("SVANALYZER_SVBENCHMARK module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.falsenegatives.vcf.gz
    echo "" | gzip > ${prefix}.falsepositives.vcf.gz
    touch ${prefix}.distances
    touch ${prefix}.log
    touch ${prefix}.report
    """
}
