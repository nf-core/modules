// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PILON {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        bam: Path,
        bai: Path,
        pilon_mode: String,
        pilon_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        improved_assembly: file("*.fasta"),
        vcf: file("*.vcf", optional: true),
        change_record: file("*.change", optional: true),
        tracks_bed: files("*.bed", optional: true),
        tracks_wig: files("*.wig", optional: true),
    )

    script:
    def args = pilon_args ?: ''
    def prefix = output_prefix ?: id
    def valid_mode = ["frags", "jumps", "unpaired", "bam"]
    if (!valid_mode.contains(pilon_mode)) {
        error("Unrecognised mode to run Pilon. Options: ${valid_mode.join(', ')}")
    }
    def mem_mb = 1024
    if (!task.memory) {
        log.info('[Pilon] Available memory not known - defaulting to 1GB. Specify process memory requirements to change this.')
    }
    else {
        mem_mb = task.memory.toGiga() < 2 ? (task.memory.toMega() * 0.8).intValue() : task.memory.toMega() - 1024
    }
    """
    # `which` allows us to get the directory that contains `pilon`, independent of whether we
    # are in a container or conda environment.
    PILON_JAR=\$(dirname \$(which pilon))/../share/pilon*/pilon.jar
    java -Xmx${mem_mb}M -jar \$PILON_JAR \\
        --genome ${fasta} \\
        --output ${prefix} \\
        ${args} \\
        --${pilon_mode} ${bam}
    """

    stub:
    def prefix = output_prefix ?: id
    def valid_mode = ["frags", "jumps", "unpaired", "bam"]
    if (!valid_mode.contains(pilon_mode)) {
        error("Unrecognised mode to run Pilon. Options: ${valid_mode.join(', ')}")
    }
    """
    touch ${prefix}.fasta
    touch ${prefix}.vcf
    touch ${prefix}.change
    touch ${prefix}.bed
    touch ${prefix}.wig
    """
}
