// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPARG_PREDICT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    /*
    We have to force docker/singularity to mount a fake file to allow reading of a problematic file with borked read-write permissions in an upstream dependency (theanos).
    Original report: https://github.com/nf-core/funcscan/issues/23
    */
    containerOptions '-v $(which bash):/usr/local/lib/python2.7/site-packages/Theano-0.8.2-py2.7.egg-info/PKG-INFO'

    input:
    record(
        id: String,
        fasta: Path,
        model: String,
        db: Path,
        deeparg_predict_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        daa: file("*.align.daa"),
        daa_tsv: file("*.align.daa.tsv"),
        arg: file("*.mapping.ARG"),
        potential_arg: file("*.mapping.potential.ARG")
    )

    script:
    def args = deeparg_predict_args ?: ''
    def prefix = output_prefix ?: id
    """
    DATABASE=`find -L ${db} -type d -name "database" | sed 's/database//'`

    # Theano needs a writable space and uses the home directory by default,
    # but the latter is not always writable, for instance when Singularity
    # is run in --no-home mode
    mkdir -p theano
    export THEANO_FLAGS="base_compiledir=\$PWD/theano"

    deeparg \\
        predict \\
        ${args} \\
        -i ${fasta} \\
        -o ${prefix} \\
        -d \$DATABASE \\
        --model ${model}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.align.daa
    touch ${prefix}.align.daa.tsv
    touch ${prefix}.mapping.ARG
    touch ${prefix}.mapping.potential.ARG
    """
}
