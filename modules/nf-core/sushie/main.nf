// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SUSHIE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        study_locus_files: List<Path>,
        ld_files: List<Path>,
        sample_sizes: String,
        sushie_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        corr: file("*.sushie.corr.tsv.gz"),
        cs: file("*.sushie.cs.tsv.gz"),
        weights: file("*.sushie.weights.tsv.gz"),
        log: file("*.log"),
    )

    script:
    def args = sushie_args ?: ''
    def prefix = output_prefix ?: id
    """
    sushie \\
    finemap \\
    --summary \\
    --gwas ${study_locus_files.join(' ')} \\
    --ld ${ld_files.join(' ')} \\
    --sample-size ${sample_sizes} \\
    --compress \\
    --output ${prefix} \\
    ${args}
    """

    stub:
    def args = sushie_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    echo "" | gzip > ${prefix}.sushie.corr.tsv.gz
    echo "" | gzip > ${prefix}.sushie.cs.tsv.gz
    echo "" | gzip > ${prefix}.sushie.weights.tsv.gz
    touch ${prefix}.log
    """
}
