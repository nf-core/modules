// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CAALM_DOWNLOADMODELS {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    output:
    record(
        models: tuple(file("models/level0", type: 'dir'), file("models/level1", type: 'dir'), file("models/level2", type: 'dir'))
    )

    script:
    """
    # Redirect all HuggingFace cache I/O to the task work directory —
    # \$HOME/.cache is read-only inside Singularity containers
    export HF_HOME=.
    export HF_HUB_DISABLE_XET=1
    python -c "from huggingface_hub import snapshot_download; snapshot_download('lczong/CAALM', local_dir='models')"
    """

    stub:
    """
    mkdir -p models/level0 models/level1 models/level2/faiss models/level2/refdb
    touch models/level2/model.pt
    """
}
