// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

include { ANNDATA_CONCAT  } from '../../../modules/nf-core/anndata/concat/main'
include { ANNDATA_CONVERT } from '../../../modules/nf-core/anndata/convert/main'

workflow H5AD_CONCAT_CONVERT_ANNDATA {
    take:
    ch_h5ad     // channel: [ val(meta), path(h5ad) ]
    samplesheet // value: path(samplesheet) or []
    group_by    // value: list of meta keys, e.g. ['input_type'], or [] to concatenate everything

    main:
    assert !('id' in group_by) : "group_by cannot include 'id': concatenated files always use id 'combined'"

    ch_concat_input = ch_h5ad
        .map { meta, h5ad ->
            def missing_keys = group_by.findAll { key -> !meta.containsKey(key) }
            assert !missing_keys : "Meta key(s) ${missing_keys} required by group_by not found for sample '${meta.id}'"
            [[id: 'combined'] + meta.subMap(group_by), h5ad]
        }
        .groupTuple(sort: { a, b -> a.name <=> b.name })

    ANNDATA_CONCAT(ch_concat_input, samplesheet)

    ANNDATA_CONVERT(ch_h5ad.mix(ANNDATA_CONCAT.out.h5ad))

    emit:
    h5ad   = ANNDATA_CONCAT.out.h5ad    // channel: [ val(meta), path(h5ad) ]
    seurat = ANNDATA_CONVERT.out.seurat // channel: [ val(meta), path(rds) ]
    sce    = ANNDATA_CONVERT.out.sce    // channel: [ val(meta), path(rds) ]
}
