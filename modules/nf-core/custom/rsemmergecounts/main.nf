// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_RSEMMERGECOUNTS {
    tag id
    label "process_medium"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        genes: Set<Path>,
        isoforms: Set<Path>,
        output_prefix: String?
    )

    stage:
    stageAs genes, 'genes/*'
    stageAs isoforms, 'isoforms/*'

    output:
    record(
        id: id,
        counts_gene: file("${prefix}.gene_counts.tsv"),
        tpm_gene: file("${prefix}.gene_tpm.tsv"),
        counts_transcript: file("${prefix}.transcript_counts.tsv"),
        tpm_transcript: file("${prefix}.transcript_tpm.tsv"),
        genes_long: file("${prefix}.genes_long.tsv"),
        isoforms_long: file("${prefix}.isoforms_long.tsv"),
    )

    script:
    prefix = output_prefix ?: id
    """
    mkdir -p tmp/genes
    cut -f 1,2 `ls ./genes/* | head -n 1` > gene_ids.txt
    for fileid in `ls ./genes/*`; do
        samplename=`basename \$fileid | sed s/\\.genes.results\$//g`
        echo \$samplename > tmp/genes/\${samplename}.counts.txt
        cut -f 5 \${fileid} | tail -n+2 >> tmp/genes/\${samplename}.counts.txt
        echo \$samplename > tmp/genes/\${samplename}.tpm.txt
        cut -f 6 \${fileid} | tail -n+2 >> tmp/genes/\${samplename}.tpm.txt
    done

    mkdir -p tmp/isoforms
    cut -f 1,2 `ls ./isoforms/* | head -n 1` > transcript_ids.txt
    for fileid in `ls ./isoforms/*`; do
        samplename=`basename \$fileid | sed s/\\.isoforms.results\$//g`
        echo \$samplename > tmp/isoforms/\${samplename}.counts.txt
        cut -f 5 \${fileid} | tail -n+2 >> tmp/isoforms/\${samplename}.counts.txt
        echo \$samplename > tmp/isoforms/\${samplename}.tpm.txt
        cut -f 6 \${fileid} | tail -n+2 >> tmp/isoforms/\${samplename}.tpm.txt
    done

    paste gene_ids.txt tmp/genes/*.counts.txt > ${prefix}.gene_counts.tsv
    paste gene_ids.txt tmp/genes/*.tpm.txt > ${prefix}.gene_tpm.tsv
    paste transcript_ids.txt tmp/isoforms/*.counts.txt > ${prefix}.transcript_counts.tsv
    paste transcript_ids.txt tmp/isoforms/*.tpm.txt > ${prefix}.transcript_tpm.tsv

    # Create long format for genes (idx=1-4, concat columns 5-7)
    echo -e "sample_name\\tgene_id\\ttranscript_id(s)\\tlength\\teffective_length\\texpected_count\\tTPM\\tFPKM" > ${prefix}.genes_long.tsv
    for fileid in `ls ./genes/*`; do
        samplename=`basename \$fileid | sed s/\\.genes.results\$//g`
        tail -n+2 \$fileid | awk -v sample=\$samplename 'BEGIN{OFS="\\t"}{print sample,\$1,\$2,\$3,\$4,\$5,\$6,\$7}' >> ${prefix}.genes_long.tsv
    done

    # Create long format for isoforms (idx=1-4, concat columns 5-8)
    echo -e "sample_name\\ttranscript_id\\tgene_id\\tlength\\teffective_length\\texpected_count\\tTPM\\tFPKM\\tIsoPct" > ${prefix}.isoforms_long.tsv
    for fileid in `ls ./isoforms/*`; do
        samplename=`basename \$fileid | sed s/\\.isoforms.results\$//g`
        tail -n+2 \$fileid | awk -v sample=\$samplename 'BEGIN{OFS="\\t"}{print sample,\$1,\$2,\$3,\$4,\$5,\$6,\$7,\$8}' >> ${prefix}.isoforms_long.tsv
    done
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.gene_counts.tsv
    touch ${prefix}.gene_tpm.tsv
    touch ${prefix}.transcript_counts.tsv
    touch ${prefix}.transcript_tpm.tsv
    touch ${prefix}.genes_long.tsv
    touch ${prefix}.isoforms_long.tsv
    """
}
