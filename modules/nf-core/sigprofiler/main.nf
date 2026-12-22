// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SIGPROFILER {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f8/f873d1079da76c439eee3567caa4156b67fd39fc04be14684c6d9b6741552d03/data' :
        'community.wave.seqera.io/library/numpy_pip_python_sigprofilerassignment_pruned:4496e590eb395815'}"

    input:
    tuple val(meta), path(tsv_list, stageAs: '*.tsv')
    val(genome)                  // genome version
    path(genome_installed_path)  //optional
    path(seeds)

    output:
    tuple val(meta), path("results/*"), emit: results_sigprofiler
    path "versions.yml"               , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:

    template "main_script.py"

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p results/input
    touch results/input/input_data.txt

    # Create per-context outputs
    for sig in SBS96 DBS78 ID83; do

        mkdir -p results/\$sig/\$sig/Suggested_Solution/COSMIC_\${sig}_Decomposed_Solution/Signatures/
        touch    results/\$sig/\$sig/Samples.txt
        touch    results/\$sig/\$sig/Suggested_Solution/COSMIC_\${sig}_Decomposed_Solution/Signatures/COSMIC_\${sig}_Signatures.txt

        type=\$(echo "\$sig" | sed 's/[0-9]*//')   # e.g. SBS96 → SBS, ID83 → ID, DBS78 → DBS
        mkdir -p results/output/\$type
        touch    results/output/\$type/${prefix}.\${sig}.all
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import sys; print(".".join(map(str, sys.version_info[:3])))')
        SigProfilerAssignment: \$(python3 -c "import SigProfilerAssignment as sig; print(sig.__version__)")
        SigProfilerExtractor: \$(python3 -c "import SigProfilerExtractor as sig; print(sig.__version__)")
        SigProfilerMatrixGenerator: \$(python3 -c "import SigProfilerMatrixGenerator as matGen; print(matGen.__version__)")
        pandas: \$(python3 -c "import pandas as pd; print(pd.__version__)")
        sigProfilerPlotting: \$(python3 -c "import sigProfilerPlotting as sig; print(sig.__version__)")
    END_VERSIONS
    """
}
