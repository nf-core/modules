// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Apply cellbender and anndata to h5ad for background and empty droplet removal

nextflow.enable.types = true

include { CELLBENDER_REMOVEBACKGROUND } from '../../../modules/nf-core/cellbender/removebackground/main'
include { ANNDATA_BARCODES            } from '../../../modules/nf-core/anndata/barcodes/main'

workflow H5AD_REMOVEBACKGROUND_BARCODES_CELLBENDER_ANNDATA {
    take:
    ch_unfiltered: Channel<UnfilteredH5ad>
    args: RemoveBackgroundArgs

    main:
    ch_cellbender = CELLBENDER_REMOVEBACKGROUND(
        ch_unfiltered.map { r -> r + args }
    )

    ch_barcodes = ANNDATA_BARCODES(
        ch_unfiltered.join(ch_cellbender, by: 'id')
    )

    emit:
    h5ad: Channel<FilteredH5ad> = ch_barcodes
}

record UnfilteredH5ad {
    id: String
    h5ad: Path
}

record RemoveBackgroundArgs {
    cellbender_removebackground_args: String?
}

record FilteredH5ad {
    id: String
    h5ad: Path
}
