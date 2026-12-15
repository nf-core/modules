// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ONCOCNV {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        normal: List<Path>,
        normal_index: List<Path>,
        tumor: List<Path>,
        tumor_index: List<Path>,
        bed: Path,
        fasta: Path,
        oncocnv_args: String?,
        oncocnv_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        png: files("*.profile.png"),
        profile: files("*.profile.txt"),
        summary: files("*.summary.txt"),
    )

    script:
    def cghseg = oncocnv_args2 ?: 'cghseg'
    def mode = oncocnv_args ?: '-m Ampli'
    def normal_id = normal.join(',')
    def tumor_id = tumor.join(',')

    """
    export R_USER_CACHE_DIR=\$(pwd)/R_cache

    perl \$(which ONCOCNV_getCounts.pl) \\
        getControlStats \\
        ${mode} \\
        -b ${bed} \\
        -c ${normal_id} \\
        -o ControlStats.txt

    perl \$(which ONCOCNV_getCounts.pl) \\
        getSampleStats \\
        ${mode} \\
        -c ControlStats.txt \\
        -s ${tumor_id} \\
        -o SampleStats.txt

    cat ControlStats.txt \\
        | grep -v start \\
        | awk '{print \$1,\$2,\$3}' \\
        | sed "s/ /\t/g" > target.bed

    perl \$(which createTargetGC.pl) \\
        -bed target.bed \\
        -fi ${fasta} \\
        -od . \\
        -of TargetGC.txt

    cat \$(which processControl.R) \\
        | R \\
        --slave \\
        --args ControlStats.txt ControlStatsProcessed.txt TargetGC.txt

    cat \$(which processSamples.R) \\
        | R \\
        --slave \\
        --args SampleStats.txt ControlStatsProcessed.txt Output.log ${cghseg}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.profile.png
    touch ${prefix}.profile.txt
    touch ${prefix}.summary.txt
    """
}
