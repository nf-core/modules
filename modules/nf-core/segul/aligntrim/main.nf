// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SEGUL_ALIGNTRIM {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/64/64e711f2715a5b5256abff27251366d00e884f16bb8725a5c1feafa31b406488/data'
        : 'community.wave.seqera.io/library/segul:0.25.0--2a351f359f6d1daa'}"

    input:
    tuple val(meta), path(aln, stageAs: "input_dir/*")

    output:
    tuple val(meta), path("${prefix}/trimmed_alignments/*"), emit: trimmed
    tuple val(meta), path("${prefix}/trimming_summary.csv"), emit: summary
    tuple val("${task.process}"), val('segul'), eval("segul --version | sed 's/segul //'"), topic: versions, emit: versions_segul

    when:
    task.ext.when == null || task.ext.when

    script:
    def args          = task.ext.args ?: ''
    prefix            = task.ext.prefix ?: "${meta.id}"
    def data_type     = args.contains('--datatype')      ? '' : '--datatype dna'
    def input_format  = args.contains('--input-format')  ? '' : '--input-format auto'
    def output_format = args.contains('--output-format') ? '' : '--output-format fasta'
    def trim_mode     = args.contains('--missing-data') || args.contains('--pinf') ? '' : '--missing-data 0.5'
    """
    # Rename input files to .fa if they have non-standard extensions
    mkdir -p staged_input
    for f in input_dir/*; do
        name=\$(basename "\$f")
        ext="\${name##*.}"
        case "\$ext" in
            fa|fas|fasta|nex|nexus|phy|phylip) new_name="\$name" ;;
            *) new_name="\${name%.*}.fa" ;;
        esac
        ln -s "\$(realpath "\$f")" "staged_input/\$new_name"
    done

    segul align trim \\
        --dir staged_input \\
        ${input_format} \\
        ${output_format} \\
        ${data_type} \\
        --output ${prefix} \\
        ${trim_mode} \\
        ${args}
    """

    stub:
    def args          = task.ext.args ?: ''
    prefix            = task.ext.prefix ?: "${meta.id}"
    def data_type     = args.contains('--datatype')       ? '' : '--datatype dna'
    def input_format  = args.contains('--input-format')  ? '' : '--input-format auto'
    def output_format = args.contains('--output-format') ? '' : '--output-format fasta'
    def trim_mode     = args.contains('--missing-data') || args.contains('--pinf') ? '' : '--missing-data 0.5'
    """
    echo ${data_type} ${input_format} ${output_format} ${trim_mode} ${args}

    mkdir -p ${prefix}/trimmed_alignments
    touch ${prefix}/trimmed_alignments/stub.fas
    touch ${prefix}/trimming_summary.csv
    """
}
