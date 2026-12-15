// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANGSD_SOAPSNPCALIBRATION {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: List<Path>,
        bam_indices: Set<Path>,
        reference_fasta: Path,
        reference_fai: Path?,
        angsd_soapsnpcalibration_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        soapsnp_calibration: file("*_calibration_matrix", type: 'dir'),
    )

    script:
    def prefix = output_prefix ?: id
    def args = angsd_soapsnpcalibration_args ?: ''

    // Touch fai index to ensure it is newer than the fasta (ANGSD requirement)
    def touch_ref = reference_fai ? "sleep 1 && touch ${reference_fai}" : ''

    // Note: -GL 3 and -minQ 0 hardcoded as required to perform SOAPsnp calibration
    """
    ${touch_ref}
    printf '%s\\n' ${bams.join(' ')} > bamlist.txt

    angsd \\
        -nThreads ${task.cpus} \\
        -bam bamlist.txt \\
        -minQ 0 \\
        -GL 3 \\
        -ref ${reference_fasta} \\
        -out ${prefix} \\
        ${args} \\
        -tmpdir ${prefix}_calibration_matrix
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir ${prefix}_calibration_matrix
    touch ${prefix}_calibration_matrix/0.counts0
    touch ${prefix}_calibration_matrix/0.qual0
    touch ${prefix}_calibration_matrix/1.counts1
    touch ${prefix}_calibration_matrix/1.qual1
    touch ${prefix}_calibration_matrix/2.counts2
    touch ${prefix}_calibration_matrix/2.qual2
    touch ${prefix}_calibration_matrix/3.counts3
    touch ${prefix}_calibration_matrix/3.qual3
    """
}
