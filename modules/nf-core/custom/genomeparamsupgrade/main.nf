// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.
process CUSTOM_GENOMEPARAMSUPGRADE {
    tag "${meta.id ?: index.name}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/cb/cb08df7bf6097af4c695c857a07209d5e9a43b2cb020ea3a4ade9b44c7609c7a/data'
        : 'community.wave.seqera.io/library/gawk:5.3.1--ddcb914899f8297f'}"

    input:
    tuple val(meta), path(index, stageAs: 'input_index')

    output:
    tuple val(meta), path('star'), emit: index
    tuple val("${task.process}"), val('gawk'), eval("awk -Wversion | sed '1!d; s/.*Awk //; s/,.*//'"), topic: versions, emit: versions_gawk

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # Materialise the index so downstream containers can read it from a single mount.
    mkdir -p star
    for f in input_index/*; do
        name=\$(basename "\$f")
        if [ "\$name" = "genomeParameters.txt" ]; then
            continue
        fi
        cp -L --reflink=auto "\$f" "star/\$name"
    done

    awk -F'\\t' -v OFS='\\t' '
        \$1 == "versionGenome" && \$2 == "20201" {
            print "versionGenome", "2.7.4a"
            seen_upgraded = 1
            next
        }
        \$1 == "genomeType"          { seen_genomeType = 1 }
        \$1 == "genomeTransformType" { seen_transformType = 1 }
        \$1 == "genomeTransformVCF"  { seen_transformVCF = 1 }
        { print }
        END {
            if (seen_upgraded) {
                if (!seen_genomeType)    print "genomeType", "Full"
                if (!seen_transformType) print "genomeTransformType", "None"
                if (!seen_transformVCF)  print "genomeTransformVCF", "-"
            }
        }
    ' "input_index/genomeParameters.txt" > star/genomeParameters.txt
    """

    stub:
    """
    # Materialise the index so downstream containers can read it from a single mount.
    mkdir -p star
    cp -L --reflink=auto input_index/* star/
    """
}
