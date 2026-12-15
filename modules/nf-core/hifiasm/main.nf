// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HIFIASM {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        long_reads: List<Path>,
        ul_reads: List<Path>?,
        paternal_kmer_dump: Path?,
        maternal_kmer_dump: Path?,
        hic_read1: Path?,
        hic_read2: Path?,
        bin_files: Set<Path>?,
        hifiasm_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        raw_unitigs: file("*.r_utg.gfa", optional: true),
        bin_files: files("*.bin", optional: true),
        processed_unitigs: file("*.p_utg.gfa", optional: true),
        primary_contigs: files("${prefix}.{p_ctg,bp.p_ctg,hic.p_ctg}.gfa", optional: true),
        alternate_contigs: file("${prefix}.{a_ctg,hic.a_ctg}.gfa", optional: true),
        hap1_contigs: file("${prefix}.*.hap1.p_ctg.gfa", optional: true),
        hap2_contigs: file("${prefix}.*.hap2.p_ctg.gfa", optional: true),
        corrected_reads: file("*.ec.fa.gz", optional: true),
        read_overlaps: file("*.ovlp.paf.gz", optional: true),
        log: file("${prefix}.stderr.log"),
    )

    script:
    def args = hifiasm_args ?: ''
    prefix = output_prefix ?: id

    def long_reads_sorted = long_reads.toSorted { read -> read.name }
    def ul_reads_sorted = ul_reads ? ul_reads.toSorted { read -> read.name } : []
    def ultralong = ul_reads ? "--ul ${ul_reads_sorted.join(' ')}" : ""

    if ([paternal_kmer_dump, maternal_kmer_dump].any { f -> f != null } && [hic_read1, hic_read2].any { f -> f != null }) {
        log.error("ERROR: hifiasm trio binning mode and Hi-C phasing can not be used at the same time.")
    }

    def input_trio = ""
    if ([paternal_kmer_dump, maternal_kmer_dump].any { f -> f != null }) {
        if (![paternal_kmer_dump, maternal_kmer_dump].every { f -> f != null }) {
            log.error("ERROR: Either the maternal or paternal kmer dump is missing!")
        }
        else {
            input_trio = "-1 ${paternal_kmer_dump} -2 ${maternal_kmer_dump}"
        }
    }

    def input_hic = ""
    if ([hic_read1, hic_read2].any { f -> f != null }) {
        if (![hic_read1, hic_read2].every { f -> f != null }) {
            log.error("ERROR: Either the forward or reverse Hi-C reads are missing!")
        }
        else {
            input_hic = "--h1 ${hic_read1} --h2 ${hic_read2}"
        }
    }
    """
    hifiasm \\
        ${args} \\
        -t ${task.cpus} \\
        ${input_trio} \\
        ${input_hic} \\
        ${ultralong} \\
        -o ${prefix} \\
        ${long_reads_sorted.join(' ')} \\
        2>| >( tee ${prefix}.stderr.log >&2 )

    if [ -f ${prefix}.ec.fa ]; then
        gzip ${prefix}.ec.fa
    fi

    if [ -f ${prefix}.ovlp.paf ]; then
        gzip ${prefix}.ovlp.paf
    fi
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.r_utg.gfa
    touch ${prefix}.ec.bin
    touch ${prefix}.ovlp.source.bin
    touch ${prefix}.ovlp.reverse.bin
    touch ${prefix}.hic.tlb.bin
    touch ${prefix}.hic.lk.bin
    touch ${prefix}.bp.p_ctg.gfa
    touch ${prefix}.p_utg.gfa
    touch ${prefix}.p_ctg.gfa
    touch ${prefix}.a_ctg.gfa
    touch ${prefix}.bp.hap1.p_ctg.gfa
    touch ${prefix}.bp.hap2.p_ctg.gfa
    echo "" | gzip > ${prefix}.ec.fa.gz
    echo "" | gzip > ${prefix}.ovlp.paf.gz
    touch ${prefix}.stderr.log
    """
}
