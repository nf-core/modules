// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANGSD_DOSAF {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    // Optional. Provides ancestral state for unfolded SFS.
    // Optional. Required for SYK model (-GL 4) only.
    // Optional. Required for -doSAF 2 (inbreeding-aware mode).
    // Optional. Required for -GL 3.
    record(
        id: String,
        bams: List<Path>,
        bam_indices: Set<Path>,
        reference_fasta: Path,
        reference_fai: Path?,
        ancestral_fasta: Path?,
        ancestral_fai: Path?,
        error_file: Path?,
        inbreeding_coefficients: Path?,
        soapsnp_calibration: Path?,
        gl_model: Integer,
        dosaf_mode: Integer,
        angsd_dosaf_args: String?,
        angsd_dosaf_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        saf: tuple(file("*.saf.idx"), file("*.saf.pos.gz"), file("*.saf.gz")),
    )

    script:
    def args = angsd_dosaf_args ?: ''
    def prefix = output_prefix ?: id

    // Validate GL model
    if (!(gl_model in [1, 2, 3, 4])) {
        error(
            "ANGSD_DOSAF: Invalid GL model '${gl_model}'. Please pass one of 1, 2, 3, or 4 as the gl_model input."
        )
    }

    // Validate doSAF mode
    if (!(dosaf_mode in [1, 2])) {
        error(
            "ANGSD_DOSAF: Invalid doSAF mode '${dosaf_mode}'. Please pass 1 or 2 as the dosaf_mode input."
        )
    }

    // Validate doSAF 2 has inbreeding coefficients
    if (dosaf_mode == 2 && !inbreeding_coefficients) {
        error(
            "ANGSD_DOSAF: -doSAF 2 requires inbreeding coefficients (indF). Please supply an inbreeding_coefficients file."
        )
    }

    // Validate doSAF 2 called alongside -doMajoMinor and -doMaf
    if (dosaf_mode == 2 && !(args.contains("-doMajorMinor"))) {
        error(
            "ANGSD_DOSAF: -doSAF 2 requires -doMajorMinor to be specified. Please include in ext.args."
        )
    }
    if (dosaf_mode == 2 && !(args.contains("-doMaf"))) {
        error(
            "ANGSD_DOSAF: -doSAF 2 requires -doMaf to be specified. Please include in ext.args."
        )
    }

    // Validate soapsnp calibration directory provided when using -GL 3
    if (gl_model == 3 && !soapsnp_calibration) {
        error(
            "ANGSD_DOSAF: -GL 3 (soapSNP model) requires calibration directory. Please supply directory."
        )
    }

    // Validate GL 4 has error file
    if (gl_model == 4 && !error_file) {
        error(
            "ANGSD_DOSAF: -GL 4 (SYK model) requires an error file. Please supply an error_file."
        )
    }

    // Compute -minInd dynamically as a fraction of the population's BAM list size
    // Default set to 0 as this mimics angsd default for minInd
    def frac = (angsd_dosaf_args2 ?: '0').toDouble()
    def n_samples = bams.size()
    def min_ind = n_samples * frac
    def min_ind_int = min_ind.intValue()
    def min_ind_arg = frac > 0 ? "-minInd ${min_ind_int < min_ind ? min_ind_int + 1 : min_ind_int}" : ''

    // Touch fai indices to ensure they are newer than their fasta (ANGSD requirement)
    def touch_ref = reference_fai ? "sleep 1 && touch ${reference_fai}" : ''
    def touch_anc = ancestral_fai ? "sleep 1 && touch ${ancestral_fai}" : ''

    // Reference / ancestral args.
    // If ancestral_fasta supplied: use as -anc and pass reference as -ref.
    // If not supplied: use reference as -anc and -ref (suitable for folded SFS via realSFS -fold 1).
    def ref_anc_arg = ancestral_fasta ? "-anc ${ancestral_fasta} -ref ${reference_fasta}" : "-anc ${reference_fasta} -ref ${reference_fasta}"

    // Optional args
    def indF_arg = inbreeding_coefficients ? "-indF ${inbreeding_coefficients}" : ""
    def errors_arg = error_file ? "-errors ${error_file}" : ""

    // SOAPsnp model (-GL 3) needs to know the name of the temp directory
    def gl3_args = gl_model == 3 ? "-tmpdir ${soapsnp_calibration}" : ""

    // SYK model (-GL 4) needs an error file and -doCounts 1
    def gl4_args = gl_model == 4 ? "${errors_arg} -doCounts 1" : ""

    """
    ${touch_ref}
    ${touch_anc}
    printf '%s\\n' ${bams.join(' ')} > bamlist.txt

    angsd \\
        -nThreads ${task.cpus} \\
        -bam bamlist.txt \\
        -GL ${gl_model} \\
        -doSAF ${dosaf_mode} \\
        ${ref_anc_arg} \\
        ${indF_arg} \\
        ${gl3_args} \\
        ${gl4_args} \\
        ${args} \\
        ${min_ind_arg} \\
        -out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.saf.idx
    echo "" | gzip > ${prefix}.saf.pos.gz
    echo "" | gzip > ${prefix}.saf.gz
    """
}
