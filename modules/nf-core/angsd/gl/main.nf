// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process ANGSD_GL {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a0/a0185040abdace3529e7c8ae31a80bd86a47577e0d2078b2223dc1b1c362e656/data'
        : 'community.wave.seqera.io/library/angsd_htslib:714d1c4bd0020e05'}"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple val(meta2), path(fasta), path(fai, stageAs: 'index/*') //Optionally.
    tuple val(meta3), path(error_file) //Optionally. Used for SYK model only.

    output:
    tuple val(meta), path("*.{glf,beagle}.gz"), emit: genotype_likelihood
    tuple val("${task.process}"), val('angsd'), eval("angsd 2>&1 | sed '1!d;s/.*version: //;s/ .*//'"), emit: versions_angsd, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    def GL_model = args.contains("-GL 1") ? 1 : args.contains("-GL 2") ? 2 : args.contains("-GL 3") ? 3 : args.contains("-GL 4") ? 4 : 0

    def ref         = fasta                   ? "-ref ${fasta}"            : ''         // Use reference fasta if provided
    def copy_fai    = fai                     ? "sleep 1 && cp ${fai} ."   : ''         // ANGSD needs a fai newer than the fasta. Copied, as touching the input breaks -resume
    def errors      = error_file              ? "-errors ${error_file}"    : ''         // Only applies to SYK model
    def output_mode = args.contains("-doGlf") ? ""                         : '-doGlf 1' // Default to outputting binary glf (10 log likelihoods) if not set in args
    // NOTE: GL is specified within args, so is not provided as a separate argument

    if (GL_model != 3 && GL_model != 4) {
        """
        ${copy_fai}
        printf '%s\n' ${bam} > bamlist.txt

        angsd \\
            -nThreads ${task.cpus} \\
            -bam bamlist.txt \\
            ${args} \\
            ${ref} \\
            ${output_mode} \\
            -out ${prefix}
        """
    } else if (GL_model == 3) {
        // No args for this part.
        // GL is hardcoded to 3 here to avoid passing all other arguments to the calibration step
        """
        ${copy_fai}
        printf '%s\n' ${bam} > bamlist.txt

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
    } else if (GL_model == 4) {
        """
        ${copy_fai}
        printf '%s\n' ${bam} > bamlist.txt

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
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.glf.gz
    """
}
