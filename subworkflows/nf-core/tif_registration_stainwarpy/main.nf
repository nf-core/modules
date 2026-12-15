// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Register H&E stained and multiplexed tissue images and transform segmentation masks using stainwarpy

nextflow.enable.types = true

include { STAINWARPY_REGISTER         } from '../../../modules/nf-core/stainwarpy/register/main'
include { STAINWARPY_EXTRACTCHANNEL   } from '../../../modules/nf-core/stainwarpy/extractchannel/main'
include { STAINWARPY_TRANSFORMSEGMASK } from '../../../modules/nf-core/stainwarpy/transformsegmask/main'

workflow TIF_REGISTRATION_STAINWARPY {
    take:
    ch_tif: Channel<TifSample>
    fixed_img: String
    final_img_sz: String
    args: StainwarpyArgs

    main:
    if (fixed_img == 'multiplexed') {
        ch_extracted = STAINWARPY_EXTRACTCHANNEL(
            ch_tif.map { r -> r + args + record(multiplx_img: r.multiplexed) }
        )
        ch_multiplexed_forward = ch_extracted.map { r -> record(id: r.id, multiplx_img: r.single_ch_image) }
    }
    else {
        ch_multiplexed_forward = ch_tif.map { r -> record(id: r.id, multiplx_img: r.multiplexed) }
    }

    opts = args + record(fixed_img: fixed_img, final_sz: final_img_sz)

    ch_register_input = ch_tif
        .join(ch_multiplexed_forward, by: 'id')
        .map { r -> r + opts + record(hne_img: r.hne, seg_mask: r.segmask) }

    ch_registered = STAINWARPY_REGISTER(ch_register_input)

    ch_transformed_segmask = STAINWARPY_TRANSFORMSEGMASK(
        ch_register_input
            .filter { r -> r.seg_mask != null }
            .join(ch_registered, by: 'id')
    )

    emit:
    registration: Channel<Registration> = ch_registered.map { r ->
        record(id: r.id, transformed_image: r.reg_image, metrics: r.reg_metrics_tform)
    }
    transformed_segmask: Channel<TransformedSegmask> = ch_transformed_segmask.map { r ->
        record(id: r.id, transformed_segmask: r.transformed_seg_mask)
    }
}

record TifSample {
    id: String
    hne: Path
    multiplexed: Path
    segmask: Path?
}

record StainwarpyArgs {
    stainwarpy_register_args: String?
    stainwarpy_extractchannel_args: String?
    stainwarpy_transformsegmask_args: String?
}

record Registration {
    id: String
    transformed_image: Path
    metrics: Path
}

record TransformedSegmask {
    id: String
    transformed_segmask: Path
}
