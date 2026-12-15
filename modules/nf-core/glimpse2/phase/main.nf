// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GLIMPSE2_PHASE {
    tag id
    label 'process_single'

    beforeScript """
    if cat /proc/cpuinfo | grep avx2 -q
    then
        echo "Feature AVX2 present on host"
    else
        echo "Feature AVX2 not present on host"
        exit 1
    fi
    """

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        input_index: List<Path>,
        bamlist: Path?,
        samples_file: Path?,
        input_region: String?,
        output_region: String?,
        reference: Path,
        reference_index: Path?,
        map: Path?,
        fasta_reference: Path?,
        fasta_reference_index: Path?,
        output_suffix: String?,
        glimpse2_phase_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        phased_variants: file("*.{vcf,vcf.gz,bcf,bgen}"),
        stats_coverage: file("*.txt.gz", optional: true),
    )

    script:
    def region = input_region ? "${output_region.replace(":", "_")}" : "${reference}"
    def args = glimpse2_phase_args ?: ""
    def prefix = output_prefix ?: "${id}_${region}"
    def suffix = output_suffix ?: "vcf.gz"
    if (!(suffix in ["vcf", "vcf.gz", "bcf", "bgen"])) {
        error("Output suffix must be one of vcf, vcf.gz, bcf, bgen. Found: ${suffix}")
    }

    def map_command = map ? "--map ${map}" : ""
    def samples_file_command = samples_file ? "--samples-file ${samples_file}" : ""
    def fasta_command = fasta_reference ? "--fasta ${fasta_reference}" : ""
    def input_region_cmd = input_region ? "--input-region ${input_region}" : ""
    def output_region_cmd = output_region ? "--output-region ${output_region}" : ""

    def input_types = input
        .collect { input_ ->
            ["cram", "bam"].any { ext_ -> "${input_}".endsWith(ext_) }
                ? "bam"
                : ["vcf", "bcf", "vcf.gz"].any { ext_ -> "${input_}".endsWith(ext_) }
                    ? "gl"
                    : input_.extension
        }
        .toUnique()
        .toList()

    if (input_types.size() > 1 || !(input_types.contains("gl") || input_types.contains("bam"))) {
        error("Input files must be of the same type and either .bam/.cram or .vcf/.vcf.gz/.bcf format. Found: ${input_types}")
    }
    def input_type = input_types[0]
    if (input_type == "gl" && input.size() > 1) {
        error("Only one input .vcf/.vcf.gz/.bcf file can be provided")
    }
    def input_list = input.size() > 1

    """
    if [ -n "${bamlist?.name ?: ''}" ] ;
    then
        input_command="--bam-list ${bamlist?.name ?: ''}"
    elif ${input_list} ;
    then
        ls -1 | grep '\\.cram\$\\|\\.bam\$' | sort > all_bam.txt
        input_command="--bam-list all_bam.txt"
    else
        if [ "${input_type}" == "bam" ];
        then
            input_command="--bam-file ${input.join(' ')}"
        elif [ "${input_type}" == "gl" ];
        then
            input_command="--input-gl ${input.join(' ')}"
        else
            echo "Input file type not recognised"
            echo "${input_type}"
            exit 1
        fi
    fi

    GLIMPSE2_phase \\
        ${args} \\
        \$input_command \\
        --reference ${reference} \\
        ${map_command} \\
        ${fasta_command} \\
        ${samples_file_command} \\
        ${input_region_cmd} \\
        ${output_region_cmd} \\
        --thread ${task.cpus} \\
        --output ${prefix}.${suffix}
    """

    stub:
    def region = input_region ? "${output_region.replace(":", "_")}" : "${reference}"
    def prefix = output_prefix ?: "${id}_${region}"
    def suffix = output_suffix ?: "vcf.gz"
    if (!(suffix in ["vcf", "vcf.gz", "bcf", "bgen"])) {
        error("Output suffix must be one of vcf, vcf.gz, bcf, bgen. Found: ${suffix}")
    }
    def create_cmd = suffix.endsWith(".gz") ? "echo | gzip > ${prefix}.${suffix}" : "touch ${prefix}.${suffix}"
    """
    ${create_cmd}
    """
}
