// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BIGSLICE_DOWNLOADDB {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bigslice_downloaddb_args: String?
    )

    output:
    record(
        id: id,
        db: file("bigslice-models", type: 'dir'),
    )

    script:
    def args = bigslice_downloaddb_args ?: ''
    """
    # Copy the script to the work directory so it writes bigslice-models/ here
    # (download_bigslice_hmmdb uses __file__ to determine the output path;
    # copying it here ensures bigslice-models/ is created in the work directory)

    cp \$(which download_bigslice_hmmdb) ./download_bigslice_hmmdb_local

    python \\
        ./download_bigslice_hmmdb_local \\
        ${args}

    """

    stub:
    """
    mkdir -p bigslice-models/biosyn_pfam bigslice-models/sub_pfams
    touch bigslice-models/biosyn_pfam/Biosyn_pfams.hmm
    touch bigslice-models/sub_pfams/corepfam.tsv
    """
}
