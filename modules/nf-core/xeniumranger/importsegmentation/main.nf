// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process XENIUMRANGER_IMPORTSEGMENTATION {
    tag id
    label 'process_high'

    container "quay.io/nf-core/xeniumranger:4.0"

    input:
    record(
        id: String,
        xenium_bundle: Path,
        transcript_assignment: Path?,
        viz_polygons: Path?,
        nuclei: Path?,
        cells: Path?,
        coordinate_transform: Path?,
        units: String?,
        expansion_distance: Integer?,
        xeniumranger_importsegmentation_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs xenium_bundle, 'bundle/'

    output:
    record(
        id: id,
        outs: file(prefix, type: 'dir'),
    )

    script:

    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("XENIUMRANGER_IMPORTSEGMENTATION module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }

    prefix = output_prefix ?: id

    // nuclei and cells are for image segmentation results
    // transcript_assignment and viz_polygons are for transcript assignment results
    // they are mutually exclusive
    if ((nuclei || cells) && (transcript_assignment || viz_polygons)) {
        error("--nuclei and --cells are for image segmentation results, which are mutually exclusive with --transcript-assignment and --viz-polygons for transcript assignment results. Please use only one of them.")
    }

    def assembled_args = []
    if (xeniumranger_importsegmentation_args) {
        assembled_args = assembled_args + [xeniumranger_importsegmentation_args.trim()]
    }
    // --expansion-distance is only valid for nuclei-based imports.
    // xeniumranger rejects it for transcript-assignment imports and cells-only imports.
    if (nuclei && expansion_distance != null) {
        assembled_args = assembled_args + ["--expansion-distance=${expansion_distance}"]
    }
    if (nuclei) {
        assembled_args = assembled_args + ["--nuclei=\"${nuclei}\""]
    }
    if (cells) {
        assembled_args = assembled_args + ["--cells=\"${cells}\""]
    }
    if (transcript_assignment) {
        assembled_args = assembled_args + ["--transcript-assignment=\"${transcript_assignment}\""]
    }
    if (viz_polygons) {
        assembled_args = assembled_args + ["--viz-polygons=\"${viz_polygons}\""]
    }
    if (coordinate_transform) {
        assembled_args = assembled_args + ["--coordinate-transform=\"${coordinate_transform}\""]
        // if coordinate_transform is provided, units must be microns
        assembled_args = assembled_args + ["--units=\"microns\""]
    }
    else if (units) {
        assembled_args = assembled_args + ["--units=\"${units}\""]
    }

    def args = assembled_args ? assembled_args.join(" \\\n        ") : ""

    """
    xeniumranger import-segmentation \\
        --id="XENIUMRANGER_IMPORTSEGMENTATION" \\
        --xenium-bundle="${xenium_bundle}" \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga()} \\
        ${args}

    rm -rf "${prefix}"
    mv XENIUMRANGER_IMPORTSEGMENTATION/outs "${prefix}"
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p "${prefix}"
    touch "${prefix}/experiment.xenium"
    """
}
