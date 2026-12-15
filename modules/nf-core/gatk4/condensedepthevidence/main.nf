// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_CONDENSEDEPTHEVIDENCE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        depth_evidence: Path,
        depth_evidence_index: Path,
        fasta: Path,
        fasta_fai: Path,
        dict: Path,
        gatk4_condensedepthevidence_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        condensed_evidence: file("*.rd.txt.gz"),
        condensed_evidence_index: file("*.rd.txt.gz.tbi")
    )

    script:
    def args = gatk4_condensedepthevidence_args ?: ''
    def prefix = output_prefix ?: id

    if ("${depth_evidence}" == "${prefix}.rd.txt.gz") {
        error("File name collision - Please specify a different prefix.")
    }

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK CondenseDepthEvidence] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }

    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        CondenseDepthEvidence \\
        --depth-evidence ${depth_evidence} \\
        --output ${prefix}.rd.txt.gz \\
        --reference ${fasta} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.rd.txt.gz
    touch ${prefix}.rd.txt.gz.tbi
    """
}
