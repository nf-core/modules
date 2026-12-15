// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CONTROLFREEC_FREEC {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mpileup_normal: Path?,
        mpileup_tumor: Path?,
        cpn_normal: Path?,
        cpn_tumor: Path?,
        minipileup_normal: Path?,
        minipileup_tumor: Path?,
        fasta: Path?,
        fai: Path?,
        snp_position: Path?,
        known_snps: Path?,
        known_snps_tbi: Path?,
        chr_directory: Path?,
        mappability: Path?,
        target_bed: Path?,
        gccontent_profile: Path?,
        controlfreec_freec_args: Map<String, Map<String, String>>?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bedgraph: file("*_ratio.BedGraph", optional: true),
        control_cpn: file("*_control.cpn", optional: true),
        sample_cpn: file("*_sample.cpn"),
        gcprofile_cpn: file("GC_profile.*.cpn", optional: true),
        BAF: file("*_BAF.txt"),
        CNV: file("*_CNVs"),
        info: file("*_info.txt"),
        ratio: file("*_ratio.txt"),
        config: file("config.txt"),
    )

    script:
    def args: Map<String, Map<String, String>> = controlfreec_freec_args ?: [:]
    def general: Map<String, String> = args["general"] ?: [:]
    def control: Map<String, String> = args["control"] ?: [:]
    def sample: Map<String, String> = args["sample"] ?: [:]
    def baf: Map<String, String> = args["BAF"] ?: [:]
    //"General" configurations
    def bedgraphoutput = general["bedgraphoutput"] ? "BedGraphOutput = ${general["bedgraphoutput"]}" : ""
    def chr_files = chr_directory ? "chrFiles =\${PWD}/${chr_directory}" : ""
    def chr_length = fai ? "chrLenFile = \${PWD}/${fai}" : ""
    def breakpointthreshold = general["breakpointthreshold"] ? "breakPointThreshold = ${general["breakpointthreshold"]}" : ""
    def breakpointtype = general["breakpointtype"] ? "breakPointType = ${general["breakpointtype"]}" : ""
    def coefficientofvariation = general["coefficientofvariation"] ? "coefficientOfVariation = ${general["coefficientofvariation"]}" : ""
    def contamination = general["contamination"] ? "contamination = ${general["contamination"]}" : ""
    def contaminationadjustment = general["contaminationadjustment"] ? "contaminationAdjustment = ${general["contaminationadjustment"]}" : ""
    def degree = general["degree"] ? "degree = ${general["degree"]}" : ""
    def forcegccontentnormalization = general["forcegccontentnormalization"] ? "forceGCcontentNormalization = ${general["forcegccontentnormalization"]}" : ""
    def gccontentprofile = gccontent_profile ? "GCcontentProfile = ${gccontent_profile}" : ""
    def mappability_cmd = mappability ? "gemMappabilityFile = \${PWD}/${mappability}" : ""
    def intercept = general["intercept"] ? "intercept = ${general["intercept"]}" : ""
    def mincnalength = general["mincnalength"] ? "minCNAlength = ${general["mincnalength"]}" : ""
    def minmappabilityperwindow = general["minmappabilityperwindow"] ? "minMappabilityPerWindow = ${general["minmappabilityperwindow"]}" : ""
    def minexpectedgc = general["minexpectedgc"] ? "minExpectedGC = ${general["minexpectedgc"]}" : ""
    def maxexpectedgc = general["maxexpectedgc"] ? "maxExpectedGC = ${general["maxexpectedgc"]}" : ""
    def minimalsubclonepresence = general["minimalsubclonepresence"] ? "minimalSubclonePresence = ${general["minimalsubclonepresence"]}" : ""
    def noisydata = general["noisydata"] ? "noisyData = ${general["noisydata"]}" : ""
    def output = output_prefix ? "outputDir = \${PWD}/${output_prefix}" : ""
    def ploidy = general["ploidy"] ? "ploidy = ${general["ploidy"]}" : ""
    def printNA = general["printNA"] ? "printNA = ${general["printNA"]}" : ""
    def readcountthreshold = general["readcountthreshold"] ? "readCountThreshold = ${general["readcountthreshold"]}" : ""
    def sex = general["sex"] ? "sex = ${general["sex"]}" : ""
    def step = general["step"] ? "step = ${general["step"]}" : ""
    def telocentromeric = general["telocentromeric"] ? "telocentromeric = ${general["telocentromeric"]} " : ""
    def uniquematch = general["uniquematch"] ? "uniqueMatch = ${general["uniquematch"]}" : ""
    def window = general["window"] ? "window = ${general["window"]}" : ""

    //"Control" configurations
    def matefile_normal = mpileup_normal ? "mateFile = \${PWD}/${mpileup_normal}" : ""
    def matecopynumberfile_normal = cpn_normal ? "mateCopyNumberFile = \${PWD}/${cpn_normal}" : ""
    def minipileup_normal_cmd = minipileup_normal ? "miniPileup = \${PWD}/${minipileup_normal}" : ""
    def inputformat_normal = control["inputformat"] ? "inputFormat = ${control["inputformat"]}" : ""
    def mateorientation_normal = control["mateorientation"] ? "mateOrientation = ${control["mateorientation"]}" : ""

    //"Sample" configuration
    def matefile_tumor = mpileup_tumor ? "mateFile = \${PWD}/${mpileup_tumor}" : ""
    def matecopynumberfile_tumor = cpn_tumor ? "mateCopyNumberFile = \${PWD}/${cpn_tumor}" : ""
    def minipileup_tumor_cmd = minipileup_tumor ? "miniPileup = \${PWD}/${minipileup_tumor}" : ""
    def inputformat_tumor = sample["inputformat"] ? "inputFormat = ${sample["inputformat"]}" : ""
    def mateorientation_tumor = sample["mateorientation"] ? "mateOrientation = ${sample["mateorientation"]}" : ""

    //"BAF" configuration
    def makepileup = snp_position ? "makePileup = \${PWD}/${snp_position}" : ""
    def fastafile = fasta ? "fastaFile = \${PWD}/${fasta}" : ""
    def minimalcoverageperposition = baf["minimalcoverageperposition"] ? "minimalCoveragePerPosition = ${baf["minimalcoverageperposition"]}" : ""
    def minimalqualityperposition = baf["minimalqualityperposition"] ? "minimalQualityPerPosition = ${baf["minimalqualityperposition"]}" : ""
    def shiftinquality = baf["shiftinquality"] ? "shiftInQuality = ${baf["shiftinquality"]}" : ""
    def snpfile = known_snps ? "SNPfile = \$PWD/${known_snps}" : ""

    //"Target" configuration
    def target_bed_cmd = target_bed ? "captureRegions = ${target_bed}" : ""

    """
    touch config.txt

    echo "[general]" >> config.txt
    echo ${bedgraphoutput} >> config.txt
    echo ${breakpointthreshold} >> config.txt
    echo ${breakpointtype} >> config.txt
    echo ${chr_files} >> config.txt
    echo ${chr_length} >> config.txt
    echo ${coefficientofvariation} >> config.txt
    echo ${contamination} >> config.txt
    echo ${contaminationadjustment} >> config.txt
    echo ${degree} >> config.txt
    echo ${forcegccontentnormalization} >> config.txt
    echo ${gccontentprofile} >> config.txt
    echo ${mappability_cmd} >> config.txt
    echo ${intercept} >> config.txt
    echo ${mincnalength} >> config.txt
    echo ${minmappabilityperwindow} >> config.txt
    echo ${minexpectedgc} >> config.txt
    echo ${maxexpectedgc} >> config.txt
    echo ${minimalsubclonepresence} >> config.txt
    echo "maxThreads = ${task.cpus}" >> config.txt
    echo ${noisydata} >> config.txt
    echo ${output} >> config.txt
    echo ${ploidy} >> config.txt
    echo ${printNA} >> config.txt
    echo ${readcountthreshold} >> config.txt
    echo ${sex} >> config.txt
    echo ${step} >> config.txt
    echo ${telocentromeric} >> config.txt
    echo ${uniquematch} >> config.txt
    echo ${window} >> config.txt

    echo "[control]" >> config.txt
    echo ${matefile_normal} >> config.txt
    echo ${matecopynumberfile_normal} >> config.txt
    echo ${minipileup_normal_cmd} >> config.txt
    echo ${inputformat_normal} >> config.txt
    echo ${mateorientation_normal} >> config.txt

    echo "[sample]" >> config.txt
    echo ${matefile_tumor} >> config.txt
    echo ${matecopynumberfile_tumor} >> config.txt
    echo ${minipileup_tumor_cmd} >> config.txt
    echo ${inputformat_tumor} >> config.txt
    echo ${mateorientation_tumor} >> config.txt

    echo "[BAF]" >> config.txt
    echo ${makepileup} >> config.txt
    echo ${fastafile} >> config.txt
    echo ${minimalcoverageperposition} >> config.txt
    echo ${minimalqualityperposition} >> config.txt
    echo ${shiftinquality} >> config.txt
    echo ${snpfile} >> config.txt

    echo "[target]" >> config.txt
    echo ${target_bed_cmd} >> config.txt

    freec -conf config.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_ratio.BedGraph
    touch ${prefix}_sample.cpn
    touch GC_profile.${prefix}.cpn
    touch ${prefix}_BAF.txt
    touch ${prefix}_CNVs
    touch ${prefix}_info.txt
    touch ${prefix}_ratio.txt
    touch config.txt
    """
}
