// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANGSD_GL {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        bai: Set<Path>,
        fasta: Path?,
        fai: Path?,
        error_file: Path?,
        angsd_gl_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        genotype_likelihood: file("*.{glf,beagle}.gz"),
    )

    script:
    def args = angsd_gl_args ?: ''
    def prefix = output_prefix ?: id

    def GL_model = args.contains("-GL 1") ? 1 : args.contains("-GL 2") ? 2 : args.contains("-GL 3") ? 3 : args.contains("-GL 4") ? 4 : 0

    def ref = fasta ? "-ref ${fasta}" : '' // Use reference fasta if provided
    def touch = fai ? "sleep 1 && touch ${fai}" : '' // Touch fai to ensure timestamp is newer than fasta
    def errors = error_file ? "-errors ${error_file}" : '' // Only applies to SYK model
    def output_mode = args.contains("-doGlf") ? "" : '-doGlf 1' // Default to outputting binary glf (10 log likelihoods) if not set in args
    // NOTE: GL is specified within args, so is not provided as a separate argument

    if (GL_model != 3 && GL_model != 4) {
        """
        ${touch}
        printf '%s\n' ${bam.join(' ')} > bamlist.txt

        angsd \\
            -nThreads ${task.cpus} \\
            -bam bamlist.txt \\
            ${args} \\
            ${ref} \\
            ${output_mode} \\
            -out ${prefix}
        """
    }
    else if (GL_model == 3) {
        // No args for this part.
        // GL is hardcoded to 3 here to avoid passing all other arguments to the calibration step
        """
        ${touch}
        printf '%s\n' ${bam.join(' ')} > bamlist.txt

        ## SOAPsnp model
        ## First get the calibration matrix. minQ MUST be 0 for this step. Will create the directory angsd_tmpdir/ with the required files for the next step.
        angsd \\
            -nThreads ${task.cpus} \\
            -bam bamlist.txt \\
            -minQ 0 \\
            -GL 3 \\
            ${ref} \\
            -out ${prefix}

        ## Then run the model
        angsd \\
            -nThreads ${task.cpus} \\
            -bam bamlist.txt \\
            ${args} \\
            ${ref} \\
            ${output_mode} \\
            -out ${prefix}
        """
    }
    else if (GL_model == 4) {
        """
        ${touch}
        printf '%s\n' ${bam.join(' ')} > bamlist.txt

        ## SYK model
        angsd \\
            -nThreads ${task.cpus} \\
            -bam bamlist.txt \\
            ${args} \\
            ${ref} \\
            ${output_mode} \\
            ${errors} \\
            -doCounts 1 \\
            -out ${prefix}
        """
    }

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.glf.gz
    """
}
