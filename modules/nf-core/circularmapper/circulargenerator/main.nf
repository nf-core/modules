// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

// This module does the following:
//creating a modified reference genome, with an elongation_factoration of the an specified amount of bases
process CIRCULARMAPPER_CIRCULARGENERATOR {

    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reference: Path,
        elongation_factor: Integer,
        target: String,
        circularmapper_circulargenerator_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*_${elongation_factor}.fasta"),
        elongated: file("*${elongation_factor}_elongated"),
    )

    script:
    def args = circularmapper_circulargenerator_args ?: ''
    def prefix = output_prefix ?: id
    def full_extension = reference.name.replaceFirst(reference.simpleName, "")
    """
    circulargenerator \
        -e ${elongation_factor} \
        -i ${reference} \
        -s ${target} \
        ${args}

    ## circulargenerator has a hardcoded output name. Rename if necessary to use prefix.
    if [[ "${reference.simpleName}_${elongation_factor}${full_extension}" != "${prefix}_${elongation_factor}.fasta" ]]; then
        mv ${reference.simpleName}_${elongation_factor}${full_extension} ${prefix}_${elongation_factor}.fasta
        mv ${reference}_${elongation_factor}_elongated ${prefix}.fasta_${elongation_factor}_elongated
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_${elongation_factor}.fasta
    touch ${prefix}.fasta_${elongation_factor}_elongated
    """
}
