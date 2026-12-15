// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METAPHLAN_METAPHLAN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        input: List<Path>,
        db_metaphlan_latest: Path,
        ignore_markers: Path?,
        save_samfile: Boolean,
        metaphlan_metaphlan_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs input, 'input/*'

    output:
    record(
        id: id,
        profile: file("${prefix}_profile.txt", optional: true),
        biom: file("${prefix}.biom", optional: true),
        mapout: file("${prefix}.mapout.bz2", optional: true),
        sam: file("${prefix}.sam.bz2", optional: true),
        vsc: file("${prefix}_vsc.tsv", optional: true),
        subsampled: file("${prefix}.subsampled.${input_type}.gz", optional: true),
    )

    script:
    def args = metaphlan_metaphlan_args ?: ''
    prefix = output_prefix ?: id
    input_type = input.join(' ') =~ /.*\.(fastq|fq)/ ? "fastq" : input.join(' ') =~ /.*\.(fasta|fna|fa)/ ? "fasta" : input.join(' ') =~ /.*\.mapout(\.bz2)?$/ ? "mapout" : "sam"
    def input_data = input_type == "fastq" && !single_end ? "${input[0]},${input[1]}" : input.join(' ')
    def is_reads = input_type in ["fastq", "fasta"]
    def profile_vsc = args.contains('--profile_vsc')
    def subsampling = (args =~ /(^|\s)--subsampling(\s|=)/).find() && !args.contains('--mapping_subsampling')
    def map_out = is_reads ? "--mapout ${prefix}.mapout.bz2" : ''
    def samfile_out = (save_samfile || profile_vsc) && is_reads ? "-s ${prefix}.sam.bz2" : ''
    def vsc_out = profile_vsc ? "--vsc_out ${prefix}_vsc.tsv" : ''
    def subsampling_out = subsampling && is_reads ? "--subsampling_output ${prefix}.subsampled.${input_type}.gz" : ''
    def ignore_markers_arg = ignore_markers ? "--ignore_markers ${ignore_markers}" : ''
    def index = args =~ /(^|\s)(--index|-x)\s/ ? '' : "--index \$BT2_DB_INDEX"
    def output_file = args.contains('--biom_format_output') ? "${prefix}.biom" : "${prefix}_profile.txt"
    """
    BT2_DB=`find -L "${db_metaphlan_latest}" -name "*rev.1.bt2*" -exec dirname {} \\; | head -n 1`
    BT2_DB_INDEX=`find -L "${db_metaphlan_latest}" -name "*.rev.1.bt2*" | sed 's/\\.rev.1.bt2.*\$//' | sed 's/.*\\///' | head -n 1`

    metaphlan \\
        --nproc ${task.cpus} \\
        --tmp_dir . \\
        --input_type ${input_type} \\
        ${input_data} \\
        ${args} \\
        ${map_out} \\
        ${samfile_out} \\
        ${vsc_out} \\
        ${subsampling_out} \\
        ${ignore_markers_arg} \\
        --db_dir "\$BT2_DB" \\
        ${index} \\
        --output_file ${output_file}

    """

    stub:
    def args = metaphlan_metaphlan_args ?: ''
    prefix = output_prefix ?: id
    input_type = input.join(' ') =~ /.*\.(fastq|fq)/ ? "fastq" : input.join(' ') =~ /.*\.(fasta|fna|fa)/ ? "fasta" : input.join(' ') =~ /.*\.mapout(\.bz2)?$/ ? "mapout" : "sam"
    def is_reads = input_type in ["fastq", "fasta"]
    def profile_vsc = args.contains('--profile_vsc')
    def subsampling = (args =~ /(^|\s)--subsampling(\s|=)/).find() && !args.contains('--mapping_subsampling')
    def output_file = args.contains('--biom_format_output') ? "${prefix}.biom" : "${prefix}_profile.txt"
    def map_cmd = is_reads ? "echo '' | bzip2 > ${prefix}.mapout.bz2" : ''
    def samfile_cmd = (save_samfile || profile_vsc) && is_reads ? "echo '' | bzip2 > ${prefix}.sam.bz2" : ''
    def vsc_cmd = profile_vsc ? "touch ${prefix}_vsc.tsv" : ''
    def subsampling_cmd = subsampling && is_reads ? "echo '' | gzip > ${prefix}.subsampled.${input_type}.gz" : ''
    """
    echo "${args}"
    touch ${output_file}
    ${map_cmd}
    ${samfile_cmd}
    ${vsc_cmd}
    ${subsampling_cmd}

    """
}
