// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EPANG_PLACE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        queryaln: Path?,
        referencealn: Path?,
        referencetree: Path?,
        bfastfile: Path?,
        binaryfile: Path?,
        epang_place_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        epang: file("./.", optional: true),
        jplace: file("*.epa_result.jplace.gz", optional: true),
        log: file("*.epa_info.log"),
    )

    script:
    def args = epang_place_args ?: ''
    def prefix = output_prefix ?: id
    def queryarg = queryaln ? "--query ${queryaln}" : ""
    def refalnarg = referencealn ? "--ref-msa ${referencealn}" : ""
    // epa-ng reads a gzipped MSA natively, but a gzipped tree fails with
    // "Treeparsing failed!", so decompress that one ahead of the run.
    def treefile = referencetree && referencetree.name.endsWith('.gz') ? referencetree.baseName : "${referencetree}"
    def gunzip = referencetree && referencetree.name.endsWith('.gz') ? "gzip -cd ${referencetree} > ${treefile}" : ""
    def reftreearg = referencetree ? "--tree ${treefile}" : ""
    def bfastarg = bfastfile ? "--bfast ${bfastfile}" : ""
    def binaryarg = binaryfile ? "--binary ${binaryfile}" : ""
    if (binaryfile && (referencealn || referencetree)) {
        error("[EPANG] Cannot supply both binary and reference MSA or reference tree. Check input")
    }
    """
    ${gunzip}

    epa-ng \\
        ${args} \\
        --threads ${task.cpus} \\
        ${queryarg} \\
        ${refalnarg} \\
        ${reftreearg} \\
        ${bfastarg} \\
        ${binaryarg}

    if [ -e epa_result.jplace ]; then
        gzip epa_result.jplace
        cp epa_result.jplace.gz ${prefix}.epa_result.jplace.gz
    fi
    [ -e epa_info.log ]      && cp epa_info.log ${prefix}.epa_info.log
    """

    stub:
    def prefix = output_prefix ?: id
    if (binaryfile && (referencealn || referencetree)) {
        error("[EPANG] Cannot supply both binary and reference MSA or reference tree. Check input")
    }
    """
    touch ${prefix}.epa_info.log
    """
}
