// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// ANGSD doCounts and contamination estimation on the X-chromosome

nextflow.enable.types = true

include { ANGSD_DOCOUNTS      } from '../../../modules/nf-core/angsd/docounts/main'
include { ANGSD_CONTAMINATION } from '../../../modules/nf-core/angsd/contamination/main'

workflow BAM_DOCOUNTS_CONTAMINATION_ANGSD {
    take:
    ch_bam: Channel<BamBai>
    hapmap_file: Value<Path>
    args: AngsdArgs

    main:
    counts = ANGSD_DOCOUNTS(
        ch_bam.map { r ->
            r + record(
                angsd_docounts_args: args.angsd_docounts_args,
            )
        }
    )

    contamination = ANGSD_CONTAMINATION(
        counts.combine(hapmap_file: hapmap_file).map { r -> r + args }
    )

    emit:
    txt: Channel<ContaminationTxt> = contamination
}

record BamBai {
    id: String
    bam: List<Path>
    bai: List<Path>
}

record AngsdArgs {
    angsd_docounts_args: String?
    angsd_contamination_args: String?
}

record ContaminationTxt {
    id: String
    txt: Path
}
