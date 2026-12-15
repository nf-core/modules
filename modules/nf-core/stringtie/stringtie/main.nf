// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STRINGTIE_STRINGTIE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        srbam: List<Path>?,
        lrbam: List<Path>?,
        mode: List<String>?,
        annotation_gtf: Path?,
        stringtie_stringtie_args: String?,
        stringtie_stringtie_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        transcript_gtf: file("${prefix}.transcripts.gtf"),
        abundance: file("${prefix}.gene.abundance.txt"),
        coverage_gtf: file("${prefix}.coverage.gtf", optional: true),
        ballgown: files("${prefix}.ballgown/*.ctab", optional: true),
    )

    script:
    def args = stringtie_stringtie_args ?: ''
    def args2 = stringtie_stringtie_args2 ?: ''
    prefix = output_prefix ?: id
    def reference = annotation_gtf ? "-G ${annotation_gtf}" : ""
    def ballgown = annotation_gtf ? "-b ${prefix}.ballgown" : ""
    def coverage = annotation_gtf ? "-C ${prefix}.coverage.gtf" : ""
    def sr = srbam ?: []
    def lr = lrbam ?: []

    // atleast one bam must be provided
    if (!sr && !lr) {
        error("At least one of srbam or lrbam must be provided for ${id}")
    }

    // check for mode validity and required inputs for each mode
    def run_mode = ''
    if (mode) {
        def valid_modes = ['expression-estimation', 'long-reads-assembly', 'mix-reads-assembly', 'nascent-aware-assembly']
        def modes = mode
        modes.each { m ->
            if (!(m in valid_modes)) {
                error("Invalid mode: ${m}. Valid options are: ${valid_modes.join(', ')}")
            }
        }

        // check for required inputs based on modes
        if (modes.contains('mix-reads-assembly') && !(sr && lr)) {
            error("mode 'mix-reads-assembly' requires both srbam and lrbam to be provided for ${id}")
        }
        if (modes.contains('long-reads-assembly') && !lr) {
            error("mode 'long-reads-assembly' requires lrbam to be provided for ${id}")
        }
        if (modes.contains('expression-estimation') && !annotation_gtf) {
            error("mode 'expression-estimation' (-e) requires annotation_gtf to be provided for ${id}")
        }

        // add mode flags based on the provided modes
        def mode_flags = []
        if (modes.contains('expression-estimation')) {
            mode_flags += (lr && !sr) ? ['-L', '-e'] : ['-e']
        }
        if (modes.contains('long-reads-assembly') && !modes.contains('expression-estimation')) {
            mode_flags += ['-L']
        }
        if (modes.contains('mix-reads-assembly')) {
            mode_flags += ['--mix']
        }
        if (modes.contains('nascent-aware-assembly')) {
            mode_flags += ['-N', '--nasc']
        }

        run_mode = mode_flags.join(' ')
    }

    // --mix requires the short-read alignments first, long-read alignments second
    def bam_inputs = (sr && lr) ? "${sr.join(' ')} ${lr.join(' ')}" : (sr ? sr.join(' ') : lr.join(' '))
    """
    stringtie \\
        -o ${prefix}.transcripts.gtf \\
        ${run_mode} \\
        ${args2} \\
        ${reference} \\
        -A ${prefix}.gene.abundance.txt \\
        ${coverage} \\
        ${ballgown} \\
        -p ${task.cpus} \\
        ${bam_inputs} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    def has_annotation = annotation_gtf ? true : false

    """
    touch ${prefix}.transcripts.gtf
    touch ${prefix}.gene.abundance.txt
    ${has_annotation ? "touch ${prefix}.coverage.gtf" : ''}
    ${has_annotation ? "mkdir -p ${prefix}.ballgown" : ''}
    ${has_annotation ? "touch ${prefix}.ballgown/e_data.ctab ${prefix}.ballgown/i_data.ctab ${prefix}.ballgown/t_data.ctab ${prefix}.ballgown/e2t.ctab ${prefix}.ballgown/i2t.ctab" : ''}
    """
}
