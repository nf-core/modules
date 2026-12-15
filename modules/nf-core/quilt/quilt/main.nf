// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process QUILT_QUILT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: List<Path>,
        bais: List<Path>,
        bamlist: Path?,
        samplename: Path?,
        reference_haplotype_file: Path,
        reference_legend_file: Path,
        posfile: Path?,
        phasefile: Path?,
        genfile: Path?,
        chr: String,
        regions_start: Integer?,
        regions_end: Integer?,
        ngen: Integer,
        buffer: Integer?,
        genetic_map: Path?,
        fasta: Path?,
        fasta_fai: Path?,
        quilt_quilt_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi", optional: true),
        rdata: file("RData", type: 'dir', optional: true),
        plots: file("plots", type: 'dir', optional: true),
    )

    script:
    def args = quilt_quilt_args ?: ''
    def prefix = output_prefix ?: id

    def extensions = bams.collect { path -> path.extension }
    def extension = extensions.toUnique()
    def list_command = extension == ["bam"]
        ? "--bamlist="
        : extension == ["cram"] ? "--reference=${fasta} --cramlist=" : ""

    def genetic_map_command = genetic_map ? "--genetic_map_file=${genetic_map}" : ""
    def posfile_command = posfile ? "--posfile=${posfile}" : ""
    def phasefile_command = phasefile ? "--phasefile=${phasefile}" : ""
    def genfile_command = genfile ? "--genfile=${genfile}" : ""
    def samplename_command = samplename ? "--sampleNames_file=${samplename}" : ""
    def start_command = regions_start ? "--regionStart=${regions_start}" : ""
    def end_command = regions_end ? "--regionEnd=${regions_end}" : ""
    def buffer_command = buffer ? "--buffer=${buffer}" : ""

    if (!(args ==~ /.*--seed.*/)) {
        args += " --seed=1"
    }

    """
    if [ -n "${bamlist?.name ?: ''}" ] ;
    then
        BAM_LIST="${bamlist?.name ?: ''}"
    else
        printf "%s\\n" ${bams.join(' ')} | tr -d '[],' > all_files.txt
        BAM_LIST="all_files.txt"
    fi

    # Fontconfig need a writable cache directory
    export XDG_CACHE_HOME=\$PWD/.cache

    QUILT.R \\
        ${list_command}\$BAM_LIST \\
        ${genetic_map_command} \\
        ${posfile_command} \\
        ${phasefile_command} \\
        ${genfile_command} \\
        ${samplename_command} \\
        --chr=${chr} \\
        ${start_command} \\
        ${end_command} \\
        ${buffer_command} \\
        --nGen=${ngen} \\
        --nCores=${task.cpus} \\
        --outputdir="." \\
        --reference_haplotype_file=${reference_haplotype_file} \\
        --reference_legend_file=${reference_legend_file} \\
        --output_filename=${prefix}.vcf.gz \\
        ${args}
    """

    stub:
    def args = quilt_quilt_args ?: ''
    def prefix = output_prefix ?: id
    def make_plots = args.contains("--make_plots=TRUE")
    def save_ref = args.contains("--save_prepared_reference=TRUE")
    def nGibbsSamples = args.contains("--nGibbsSamples=") ? args.replaceFirst(/^.*?--nGibbsSamples=/, '').replaceFirst(/ .*/, '') : '7'
    def n_seek_its = args.contains("--n_seek_its=") ? args.replaceFirst(/^.*?--n_seek_its=/, '').replaceFirst(/ .*/, '') : '3'

    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    if [ "${save_ref}" == true ]
    then
        mkdir -p RData
        touch "RData/QUILT_prepared_reference.${chr}.${regions_start}.${regions_end}.RData"
    fi
    if [ "${make_plots}" == true ]
    then
        mkdir -p plots
        for nGibbs in {0..${nGibbsSamples}}
        do
            touch "plots/haps.${prefix}.${chr}.${regions_start}.${regions_end}_igs.\$((nGibbs+1)).0.truth.png"
            for its in {1..${n_seek_its}}
            do
                touch "plots/haps.${prefix}.${chr}.${regions_start}.${regions_end}_igs.\$((nGibbs+1)).it\$its.gibbs.png"
            done
        done
    fi
    """
}
