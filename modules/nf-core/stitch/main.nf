// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STITCH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        collected_crams: List<Path>,
        collected_crais: List<Path>,
        cramlist: Path?,
        samplename: Path?,
        posfile: Path,
        input: Path?,
        genetic_map: Path?,
        rdata: Path?,
        chromosome_name: String,
        start: Integer?,
        end: Integer?,
        buffer: Integer?,
        K: Integer,
        nGen: Integer,
        fasta: Path?,
        fasta_fai: Path?,
        seed: Integer?,
        rsync_args: String?,
        stitch_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs input, 'input'
    stageAs rdata, 'RData_in'

    output:
    record(
        id: id,
        input: file("input", type: 'dir'),
        rdata: file("RData", type: 'dir'),
        plots: file("plots", type: 'dir', optional: generate_input_only),
        vcf: file("*.vcf.gz", optional: generate_input_only || bgen_output),
        bgen: file("*.bgen", optional: generate_input_only || !bgen_output),
    )

    script:
    def prefix = output_prefix ?: id
    def args = rsync_args ?: ""
    def args2 = stitch_args ?: ""

    generate_input_only = args2.contains("--generateInputOnly TRUE")
    bgen_output = args2.contains("--output_format bgen")
    def suffix = bgen_output ? "bgen" : "vcf.gz"

    def reads_ext = collected_crams ? collected_crams.collect { path -> path.extension }.toUnique() : []

    if (reads_ext.size() > 1) {
        error("STITCH process: Mixed input read file types detected: ${reads_ext}. Please provide either all BAM or all CRAM files.")
    }
    def cramlist_cmd = cramlist && reads_ext == ["cram"] ? "--cramlist ${cramlist}" : ""
    def bamlist_cmd = cramlist && reads_ext == ["bam"] ? "--bamlist ${cramlist}" : ""

    def reference_cmd = fasta ? "--reference ${fasta}" : ""
    def has_region = start != null && end != null
    def has_buffer = buffer != null
    def original_region_name = has_region ? "${chromosome_name}.${start}.${end}" : chromosome_name
    def regenerate_input_cmd = input && rdata && !cramlist ? "--regenerateInput FALSE --originalRegionName ${original_region_name}" : ""
    def samplename_cmd = samplename ? "--sampleNames_file ${samplename}" : ""
    def genetic_map_command = genetic_map ? "--genetic_map_file=${genetic_map}" : ""
    def start_command = has_region ? "--regionStart ${start}" : ""
    def end_command = has_region ? "--regionEnd ${end}" : ""
    def buffer_command = has_region && has_buffer ? "--buffer ${buffer}" : ""

    // Rsync and Stitch command to copy RData from previous run if available
    def rsync_cmd = rdata ? "rsync -rL ${rdata}/ RData" : ""
    def stitch_cmd = seed ? "Rscript <(cat \$(which STITCH.R) | tail -n +2 | cat <(echo 'set.seed(${seed})') -)" : "STITCH.R"

    """
    ${rsync_cmd} ${args}

    ${stitch_cmd} \\
        --chr ${chromosome_name} \\
        --posfile ${posfile} \\
        --outputdir . \\
        --nCores ${task.cpus} \\
        --K ${K} \\
        --nGen ${nGen} \\
        ${cramlist_cmd} \\
        ${bamlist_cmd} \\
        ${reference_cmd} \\
        ${regenerate_input_cmd} \\
        ${samplename_cmd} \\
        ${genetic_map_command} \\
        ${start_command} \\
        ${end_command} \\
        ${buffer_command} \\
        --output_filename ${prefix}.${suffix} \\
        ${args2}
    """

    stub:
    def prefix = output_prefix ?: id
    def args2 = stitch_args ?: ""

    def nb_samples = collected_crams.size()
    generate_input_only = args2.contains("--generateInputOnly TRUE")
    bgen_output = args2.contains("--output_format bgen")

    def generate_plots_cmd = !generate_input_only
    def generate_file_cmd = !generate_input_only ? bgen_output ? "touch ${prefix}.bgen" : "echo '' | gzip > ${prefix}.vcf.gz" : ""

    """
    mkdir -p input
    for i in {1..${nb_samples}}
    do
        touch "input/sample.\$i.input.${chromosome_name}.RData"
    done

    ${generate_file_cmd}

    mkdir -p RData
    touch "RData/EM.all.${chromosome_name}.RData"
    touch "RData/end.${chromosome_name}.RData"
    touch "RData/sampleNames.${chromosome_name}.RData"
    touch "RData/start.${chromosome_name}.RData"
    touch "RData/startEM.${chromosome_name}.RData"

    if [ "${generate_plots_cmd}" == true ]
    then
        mkdir -p plots
        touch "plots/alphaMat.${chromosome_name}.all.s.1.png"
        touch "plots/alphaMat.${chromosome_name}.normalized.s.1.png"
        touch "plots/hapSum.${chromosome_name}.s.1.png"
        touch "plots/hapSum_log.${chromosome_name}.s.1.png"
        touch "plots/metricsForPostImputationQC.${chromosome_name}.sample.jpg"
        touch "plots/metricsForPostImputationQCChromosomeWide.${chromosome_name}.sample.jpg"
        touch "plots/r2.${chromosome_name}.goodonly.jpg"
    fi
    """
}
