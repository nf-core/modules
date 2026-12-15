// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PHANTOMPEAKQUALTOOLS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        phantompeakqualtools_args: String?,
        phantompeakqualtools_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        spp: file("*.out"),
        pdf: file("*.pdf"),
        rdata: file("*.Rdata"),
    )

    script:
    def args = phantompeakqualtools_args ?: ''
    def args2 = phantompeakqualtools_args2 ?: ''
    def prefix = output_prefix ?: id

    """
    RUN_SPP=`which run_spp.R`
    Rscript ${args} -e "library(caTools); source(\\"\$RUN_SPP\\")" -c="${bam}" -savp="${prefix}.spp.pdf" -savd="${prefix}.spp.Rdata" -out="${prefix}.spp.out" ${args2}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.spp.pdf
    touch ${prefix}.spp.Rdata
    touch ${prefix}.spp.out
    """
}
