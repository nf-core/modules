nextflow.enable.types = true

process COLABFOLD_DOWNLOADMODELS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        model_type: String
    )

    output:
    record(
        id: id,
        weights: file("weights"),
    )

    script:
    """
    # Same downloader colabfold_batch calls itself; it also writes the
    # params/download*_finished.txt marker that colabfold_batch checks for
    python -c "from pathlib import Path; from colabfold.download import download_alphafold_params; download_alphafold_params('${model_type}', Path('weights'))"
    """

    stub:
    def markers = [
        alphafold2_multimer_v1: 'download_complexes_multimer_v1_finished.txt',
        alphafold2_multimer_v2: 'download_complexes_multimer_v2_finished.txt',
        alphafold2_multimer_v3: 'download_complexes_multimer_v3_finished.txt',
        deepfold_v1: 'download_deepfold-v1_finished.txt',
    ]
    """
    mkdir -p weights/params
    touch weights/params/${markers[model_type] ?: 'download_finished.txt'}
    """
}
