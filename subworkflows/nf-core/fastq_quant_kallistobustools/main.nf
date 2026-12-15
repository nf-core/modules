// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { KALLISTOBUSTOOLS_COUNT } from '../../../modules/nf-core/kallistobustools/count/main'
include { KALLISTOBUSTOOLS_REF   } from '../../../modules/nf-core/kallistobustools/ref/main'

workflow FASTQ_QUANT_KALLISTOBUSTOOLS {
    take:
    genome_fasta: Path?            // required when no index and txp2gene are given
    gtf: Path?                     // required when no index and txp2gene are given
    kallisto_index: Path?          // prebuilt index
    txp2gene: Path?                // transcript-to-gene map
    t1c: Path?                     // cDNA capture list
    t2c: Path?                     // intron capture list
    protocol: String               // sequencing technology
    kb_workflow: String            // standard, nac, or lamanno
    ch_fastq: Channel<FastqSample>
    args: KallistoCountArgs

    main:
    if (txp2gene != null && kallisto_index != null) {
        ch_ref = channel.value(record(index: kallisto_index, t2g: txp2gene, t1c: t1c, t2c: t2c))
    }
    else if (genome_fasta != null && gtf != null) {
        ch_ref = KALLISTOBUSTOOLS_REF(
            record(id: 'kallisto_ref', fasta: genome_fasta, gtf: gtf, workflow_mode: kb_workflow)
        ).map { r ->
            record(index: r.index, t2g: r.t2g, t1c: r.cdna_t2c, t2c: r.intron_t2c)
        }
    }
    else {
        error("Must provide a genome fasta file ('--fasta') and a gtf file ('--gtf') if no index is given!")
    }

    ch_count = KALLISTOBUSTOOLS_COUNT(
        ch_fastq.combine(ch_ref).map { r, ref ->
            r + args + record(
                index: ref.index,
                t2g: ref.t2g,
                t1c: ref.t1c,
                t2c: ref.t2c,
                technology: protocol,
                workflow_mode: kb_workflow,
            )
        }
    )

    ch_counts = ch_count.map { r ->
        def raw = r.count.resolve('counts_unfiltered')
        def filtered = r.count.resolve('counts_filtered')
        record(
            id: r.id,
            counts: r.count,
            counts_raw: raw.exists() ? raw : null,
            counts_filtered: filtered.exists() ? filtered : null,
        )
    }

    emit:
    counts: Channel<KallistoCounts> = ch_counts
    txp2gene: Value<Path> = ch_ref.map { ref -> ref.t2g }
}

record FastqSample {
    id: String
    reads: List<Path>
}

record KallistoReference {
    index: Path
    t2g: Path
    t1c: Path?
    t2c: Path?
}

record KallistoCountArgs {
    kallistobustools_count_args: String?
}

record KallistoCounts {
    id: String
    counts: Path
    counts_raw: Path?
    counts_filtered: Path?
}
