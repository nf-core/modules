// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AMPS {
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        maltextract_results: Path,
        taxon_list: Path,
        filter: String,
        amps_args: String?
    )

    stage:
    stageAs maltextract_results, 'maltextract_results/*'

    output:
    record(
        id: id,
        json: file("results/heatmap_overview_Wevid.json"),
        summary_pdf: file("results/heatmap_overview_Wevid.pdf"),
        tsv: file("results/heatmap_overview_Wevid.tsv"),
        candidate_pdfs: file("results/pdf_candidate_profiles/", type: 'dir'),
    )

    script:
    def args = amps_args ?: ''
    """
    # AMPS writes its output into the MaltExtract results directory.
    # Work on a copy, so the (symlinked) input is not modified, which would break caching on -resume.
    cp -rL ${maltextract_results} results

    postprocessing.AMPS.r \\
        -r results \\
        -n ${taxon_list} \\
        -m ${filter} \\
        -t ${task.cpus} \\
        -j \\
        ${args}

    """

    stub:

    """
    mkdir -p results/pdf_candidate_profiles
    touch results/heatmap_overview_Wevid.json
    touch results/heatmap_overview_Wevid.pdf
    touch results/heatmap_overview_Wevid.tsv
    """
}
