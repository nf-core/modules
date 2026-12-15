// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BBMAP_PILEUP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path?,
        orfs: Path?,
        reports: List<String>?,
        save_outsam: Boolean?,
        bbmap_pileup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        covstats: file("${prefix}.coverage.stats.txt"),
        hist: file("${prefix}.coverage.hist.txt"),
        log: file("${prefix}.pileup.log"),
        basecov: file("${prefix}.coverage.basecov.txt", optional: true),
        bincov: file("${prefix}.coverage.bincov.txt", optional: true),
        rpkm: file("${prefix}.coverage.rpkm.txt", optional: true),
        rangecov: file("${prefix}.coverage.rangecov.txt", optional: true),
        normcov: file("${prefix}.coverage.normcov.txt", optional: true),
        normcovo: file("${prefix}.coverage.normcovo.txt", optional: true),
        orfcov: file("${prefix}.coverage.orf.txt", optional: true),
        sam: file("${prefix}.coverage.sam", optional: true),
    )

    script:
    def args = bbmap_pileup_args ?: ''
    prefix = output_prefix ?: id
    def ref = fasta ? "ref=\"${fasta.name}\"" : ''
    def orf_in = orfs ? "fastaorf=\"${orfs.name}\" outorf=\"${prefix}.coverage.orf.txt\"" : ''
    def report_args = bbmapPileupReports(reports).collect { param -> "${param}=\"${prefix}.coverage.${param}.txt\"" }.join(' ')
    def outsam = save_outsam ? "outsam=\"${prefix}.coverage.sam\"" : ''
    """
    pileup.sh \\
        -Xmx${task.memory.toGiga()}g \\
        threads=${task.cpus} \\
        in="${bam.name}" \\
        out="${prefix}.coverage.stats.txt" \\
        hist="${prefix}.coverage.hist.txt" \\
        ${ref} \\
        ${orf_in} \\
        ${report_args} \\
        ${outsam} \\
        ${args} \\
        &> "${prefix}.pileup.log"
    """

    stub:
    def args = bbmap_pileup_args ?: ''
    prefix = output_prefix ?: id
    def touch_orf = orfs ? "touch \"${prefix}.coverage.orf.txt\"" : ''
    def touch_reports = bbmapPileupReports(reports).collect { param -> "touch \"${prefix}.coverage.${param}.txt\"" }.join('\n    ')
    def touch_outsam = save_outsam ? "touch \"${prefix}.coverage.sam\"" : ''
    """
    echo "${args}"

    touch "${prefix}.coverage.stats.txt"
    touch "${prefix}.coverage.hist.txt"
    touch "${prefix}.pileup.log"
    ${touch_orf}
    ${touch_reports}
    ${touch_outsam}
    """
}

// pileup.sh parameter for each requested report, named after the emit; its file is ${prefix}.coverage.<name>.txt
def bbmapPileupReports(reports: List<String>?) -> List<String> {
    def valid_reports: List<String> = ['basecov', 'bincov', 'rpkm', 'rangecov', 'normcov', 'normcovo']
    def requested: List<String> = reports ? reports.findAll { name -> name != null }.toList() : []
    def unknown = requested.findAll { name -> name !in valid_reports }
    if (unknown) {
        error("Invalid reports '${unknown.join("', '")}'. Valid options: ${valid_reports.join(', ')}")
    }
    return valid_reports.findAll { name -> name in requested }.toList()
}
