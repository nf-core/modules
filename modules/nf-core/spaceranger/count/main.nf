// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SPACERANGER_COUNT {
    tag id
    label 'process_high'

    container "quay.io/nf-core/spaceranger:9c5e7dc93c32448e"

    input:
    record(
        id: String,
        reads: List<Path>,
        image: Path?,
        cytaimage: Path?,
        darkimage: List<Path>?,
        colorizedimage: Path?,
        alignment: Path?,
        slidefile: Path?,
        reference: Path,
        probeset: Path?,
        slide: String,
        area: String,
        spaceranger_count_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        outs: files("outs/**"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("SPACERANGER_COUNT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = spaceranger_count_args ?: ''
    def prefix = output_prefix ?: id
    // Add flags for optional inputs on demand.
    def probeset_opt = probeset ? "--probe-set=\"${probeset}\"" : ""
    def alignment_opt = alignment ? "--loupe-alignment=\"${alignment}\"" : ""
    def slidefile_opt = slidefile ? "--slidefile=\"${slidefile}\"" : ""
    def image_opt = image ? "--image=\"${image}\"" : ""
    def cytaimage_opt = cytaimage ? "--cytaimage=\"${cytaimage}\"" : ""
    def darkimage_opt = darkimage ? "--darkimage=\"${darkimage.join(' ')}\"" : ""
    def colorizedimage_opt = colorizedimage ? "--colorizedimage=\"${colorizedimage}\"" : ""
    if (slide ==~ /visium-(.*)/ && area == "" && slidefile_opt == "") {
        slide_and_area = "--unknown-slide=\"${slide}\""
    }
    else {
        slide_and_area = "--slide=\"${slide}\" --area=\"${area}\""
    }
    """
    spaceranger count \\
        --id="${prefix}" \\
        --sample="${id}" \\
        --fastqs=. \\
        --transcriptome="${reference}" \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga()} \\
        ${image_opt} \\
        ${cytaimage_opt} \\
        ${darkimage_opt} \\
        ${colorizedimage_opt} \\
        ${slide_and_area} \\
        ${probeset_opt} \\
        ${alignment_opt} \\
        ${slidefile_opt} \\
        ${args}
    mv ${prefix}/outs outs
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("SPACERANGER_COUNT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    """
    mkdir -p outs/
    touch outs/fake_file.txt
    """
}
