// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STITCHR_STITCHRDL {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        species: String,
        stitchr_stitchrdl_args: String?
    )

    output:
    record(
        id: id,
        stitchrdl_data: tuple(species, file("Data/", type: 'dir')),
    )

    script:
    def args = stitchr_stitchrdl_args ?: ''
    """
    # site-packages is not writable when the container runs as a non-root user, so seed a writable copy of the packaged Data package in the work directory
    packaged_data=\$(python -c "import importlib.resources as r; print(r.files('Data'))")
    cp -rL "\$packaged_data" Data
    chmod -R u+w Data

    # resolve the "Data" package import to the writable copy
    export PYTHONPATH="\$PWD\${PYTHONPATH:+:\$PYTHONPATH}"

    stitchrdl \\
        ${args} \\
        -s ${species}

    # drop .pyc caches so the emitted Data directory is reproducible across runs
    find Data -type d -name __pycache__ -exec rm -rf {} +
    """

    stub:
    """
    mkdir -p Data/${species.toUpperCase()} Data/kazusa
    touch Data/__init__.py
    touch Data/additional-genes.fasta
    touch Data/linkers.tsv
    touch Data/kazusa/${species.toUpperCase()}.txt
    touch Data/${species.toUpperCase()}/C-region-motifs.tsv
    touch Data/${species.toUpperCase()}/J-region-motifs.tsv
    touch Data/${species.toUpperCase()}/TRA.fasta
    touch Data/${species.toUpperCase()}/TRB.fasta
    touch Data/${species.toUpperCase()}/TRD.fasta
    touch Data/${species.toUpperCase()}/TRG.fasta
    touch Data/${species.toUpperCase()}/data-production-date.tsv
    touch Data/${species.toUpperCase()}/imgt-data.fasta
    """
}
