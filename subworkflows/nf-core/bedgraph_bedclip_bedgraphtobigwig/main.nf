// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Run bedClip and bedGraphToBigWig

nextflow.enable.types = true

include { UCSC_BEDCLIP          } from '../../../modules/nf-core/ucsc/bedclip/main'
include { UCSC_BEDGRAPHTOBIGWIG } from '../../../modules/nf-core/ucsc/bedgraphtobigwig/main'

workflow BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG {
    take:
    bedgraph: Channel<BedGraph>
    sizes: Value<Path>
    args: BedGraphArgs

    main:

    // Clip bedGraph file
    ch_clipped = UCSC_BEDCLIP(
        bedgraph.combine(sizes: sizes).map { r -> r + args + record(output_prefix: "${r.id}.clip") }
    )

    // Convert bedGraph to bigWig
    ch_bigwig = UCSC_BEDGRAPHTOBIGWIG(
        ch_clipped.combine(sizes: sizes).map { r -> r + args }
    )

    emit:
    bigwig: Channel<BigWig> = ch_clipped.join(ch_bigwig, by: 'id')
}

record BedGraph {
    id: String
    bedgraph: Path
}

record BedGraphArgs {
    ucsc_bedclip_args: String?
    ucsc_bedgraphtobigwig_args: String?
}

record BigWig {
    id: String
    bedgraph: Path
    bigwig: Path
}
