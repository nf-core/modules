// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_PRINTSVEVIDENCE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        evidence_files: List<Path>,
        evidence_indices: Set<Path>,
        bed: Path?,
        fasta: Path?,
        fasta_fai: Path?,
        dict: Path,
        gatk4_printsvevidence_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        printed_evidence: file("*.txt.gz"),
        printed_evidence_index: file("*.txt.gz.tbi")
    )

    script:
    def args = gatk4_printsvevidence_args ?: ''
    def prefix = output_prefix ?: id
    def intervals = bed ? "--intervals ${bed}" : ""
    def reference = fasta ? "--reference ${fasta}" : ""
    def input_files = evidence_files.collect { evidence -> "--evidence-file ${evidence}" }.join(' ')

    def file_name = evidence_files[0].name

    def file_type = file_name ==~ /.*.sr.txt.*/
        ? "sr"
        : file_name ==~ /.*.pe.txt.*/
            ? "pe"
            : file_name ==~ /.*.baf.txt.*/
                ? "baf"
                : file_name ==~ /.*.rd.txt.*/
                    ? "rd"
                    : ''

    if (!file_type) {
        error("The input file name should contain one of the following: '.sr.txt', '.pe.txt', '.baf.txt', '.rd.txt'")
    }

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK PRINTSVEVIDENCE] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        PrintSVEvidence \\
        ${input_files} \\
        --sequence-dictionary ${dict} \\
        ${intervals} \\
        ${reference} \\
        --output ${prefix}.${file_type}.txt.gz \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def file_name = evidence_files[0].name
    def file_type = file_name ==~ /.*.sr.txt.*/
        ? "sr"
        : file_name ==~ /.*.pe.txt.*/
            ? "pe"
            : file_name ==~ /.*.baf.txt.*/
                ? "baf"
                : file_name ==~ /.*.rd.txt.*/
                    ? "rd"
                    : 'false'
    """
    echo "" | gzip > ${prefix}.${file_type}.txt.gz
    touch ${prefix}.${file_type}.txt.gz.tbi
    """
}
