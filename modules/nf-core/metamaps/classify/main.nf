// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METAMAPS_CLASSIFY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        classification_res: Path,
        meta_file: Path,
        meta_unmappedreadsLengths: Path,
        para_file: Path,
        database_folder: Path,
        metamaps_classify_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        wimp: file("*classification_res.EM.WIMP"),
        evidence_unknown_species: file("*classification_res.EM.evidenceUnknownSpecies"),
        reads2taxon: file("*classification_res.EM.reads2Taxon"),
        em: file("*classification_res.EM"),
        contig_coverage: file("*classification_res.EM.contigCoverage"),
        length_and_id: file("*classification_res.EM.lengthAndIdentitiesPerMappingUnit"),
        krona: file("*classification_res.EM.reads2Taxon.krona"),
    )

    script:
    def args = metamaps_classify_args ?: ''
    """
    metamaps \\
        classify \\
        ${args} \\
        --mappings ${classification_res} \\
        --threads ${task.cpus} \\
        --DB ${database_folder}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_classification_res.EM.WIMP
    touch ${prefix}_classification_res.EM.evidenceUnknownSpecies
    touch ${prefix}_classification_res.EM.reads2Taxon
    touch ${prefix}_classification_res.EM
    touch ${prefix}_classification_res.EM.contigCoverage
    touch ${prefix}_classification_res.EM.lengthAndIdentitiesPerMappingUnit
    touch ${prefix}_classification_res.EM.reads2Taxon.krona
    """
}
