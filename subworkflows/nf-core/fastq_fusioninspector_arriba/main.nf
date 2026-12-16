// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

//
// Validate fusions with FusionInspector and visualise the confirmed fusions with Arriba
//

include { ARRIBA_VISUALISATION } from '../../../modules/nf-core/arriba/visualisation/main'
include { FUSIONINSPECTOR      } from '../../../modules/nf-core/fusioninspector/main'

workflow FASTQ_FUSIONINSPECTOR_ARRIBA {
    take:
    ch_reads           // channel: [ val(meta), [ path(reads) ] ]
    ch_fusions         // channel: [ val(meta), path(fusions) ]
    ch_bam_bai         // channel: [ val(meta), path(bam), path(bai) ], the BAM and BAI may be empty ([])
    ch_starfusion_ref  // channel: [ val(meta), path(ctat_genome_lib) ]
    ch_gtf             // channel: [ val(meta), path(gtf) ]
    ch_protein_domains // channel: [ val(meta), path(gff3) ], the GFF3 may be empty ([])
    ch_cytobands       // channel: [ val(meta), path(tsv) ], the TSV may be empty ([])
    skip_visualisation // val: boolean

    main:
    ch_visualisation = channel.empty()

    // FusionInspector exits with an error if it can't test any of the fusions of a sample
    ch_annotated_genes = ch_starfusion_ref.map { _meta, reference -> [[names: readAnnotatedGenes(reference)]] }
    ch_fusioninspector_input = ch_reads
        .join(ch_fusions)
        .combine(ch_annotated_genes)
        .branch { meta, reads, fusions, genes ->
            testable: hasTestableFusions(fusions, genes.names)
                return [meta, reads, fusions]
            not_testable: true
                return meta
        }
    ch_fusioninspector_input.not_testable.subscribe { meta ->
        log.warn("FUSIONINSPECTOR can't test any fusion of sample '${meta.id}', because they are within a single gene or their genes are missing from the STAR-Fusion reference. Skipping this sample.")
    }

    FUSIONINSPECTOR(ch_fusioninspector_input.testable, ch_starfusion_ref)

    // FusionInspector creates empty files if it confirms no fusions, but stub files are always empty
    ch_confirmed = FUSIONINSPECTOR.out.tsv.branch { _meta, tsv ->
        fusions: workflow.stubRun || tsv.size() > 0
        no_fusions: true
    }
    ch_confirmed.no_fusions.subscribe { meta, _tsv ->
        log.warn("FUSIONINSPECTOR confirmed no fusions for sample '${meta.id}'.")
    }

    if (!skip_visualisation) {
        ARRIBA_VISUALISATION(
            ch_bam_bai.join(ch_confirmed.fusions),
            ch_gtf,
            ch_protein_domains,
            ch_cytobands,
        )
        ch_visualisation = ARRIBA_VISUALISATION.out.pdf
    }

    emit:
    tsv           = FUSIONINSPECTOR.out.tsv          // channel: [ val(meta), path(tsv) ]
    abridged_tsv  = FUSIONINSPECTOR.out.abridged_tsv // channel: [ val(meta), path(tsv) ]
    gtf           = FUSIONINSPECTOR.out.out_gtf      // channel: [ val(meta), path(gtf) ]
    html          = FUSIONINSPECTOR.out.html         // channel: [ val(meta), path(html) ]
    inspector_log = FUSIONINSPECTOR.out.log          // channel: [ val(meta), path(log) ]
    igv_inputs    = FUSIONINSPECTOR.out.igv_inputs   // channel: [ val(meta), path(igv_inputs) ]
    visualisation = ch_visualisation                 // channel: [ val(meta), path(pdf) ]
}

// IDs and names of the genes in the annotation that FusionInspector uses
def readAnnotatedGenes(reference) {
    def gene_spans = reference.resolve('ref_annot.gtf.gene_spans')
    if (!gene_spans.exists()) {
        return [] as Set
    }
    return gene_spans
        .readLines()
        .collect { line -> line.split('\t') }
        .findAll { columns -> columns.size() > 5 }
        .collectMany { columns -> [columns[0], columns[5]] }
        .toSet()
}

// FusionInspector ignores fusions of a gene with itself and fusions with genes that are not annotated
def hasTestableFusions(fusion_list, annotated_genes) {
    def fusions = fusion_list
        .readLines()
        .findAll { line -> line.trim() && !line.startsWith('#') }
        .collect { line -> line.tokenize()[0].split(/--|::/).toList() }

    // FusionInspector handles empty lists and also accepts the output of STAR-Fusion
    if (!fusions || fusions.any { genes -> genes.size() != 2 }) {
        return true
    }

    return fusions.any { genes ->
        genes[0] != genes[1] && (!annotated_genes || genes.every { gene ->
            // FusionInspector can split readthrough genes into their parts
            gene in annotated_genes || gene.tokenize('-').every { part -> part in annotated_genes }
        })
    }
}
