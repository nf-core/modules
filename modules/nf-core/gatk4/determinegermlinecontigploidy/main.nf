// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_DETERMINEGERMLINECONTIGPLOIDY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        counts: List<Path>,
        bed: Path?,
        exclude_beds: List<Path>?,
        ploidy_model: Path?,
        contig_ploidy_table: Path?,
        gatk4_determinegermlinecontigploidy_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        calls: file("${prefix}-calls"),
        model: file("${prefix}-model", optional: true),
    )

    script:
    def args = gatk4_determinegermlinecontigploidy_args ?: ''
    prefix = output_prefix ?: id
    def intervals = bed ? "--intervals ${bed}" : ""
    def exclude = exclude_beds ? exclude_beds.collect { bed_ -> "--exclude-intervals ${bed_}" }.join(" ") : ""
    def contig_ploidy = contig_ploidy_table ? "--contig-ploidy-priors ${contig_ploidy_table}" : ""
    def model = ploidy_model ? "--model ${ploidy_model}" : ""
    def input_list = counts.collect { count -> "--input ${count}" }.join(" ")

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK DetermineGermlineContigPloidy] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    export THEANO_FLAGS="base_compiledir=\$PWD"
    export PYTENSOR_FLAGS="base_compiledir=\$PWD"
    export MPLCONFIGDIR="\$PWD"
    export XDG_CACHE_HOME="\$PWD"
    export OMP_NUM_THREADS=${task.cpus}
    export MKL_NUM_THREADS=${task.cpus}

    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        DetermineGermlineContigPloidy \\
        ${input_list} \\
        --output ./ \\
        --output-prefix ${prefix} \\
        ${intervals} \\
        ${exclude} \\
        ${contig_ploidy} \\
        ${model} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}-calls
    touch ${prefix}-model
    """
}
