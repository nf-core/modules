// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COPTR_MAP {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        fasta: Set<Path>,
        index_id: String,
        index: Path,
        coptr_map_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fasta, "fastafolder/*"

    output:
    record(
        id: id,
        bam: file("*.bam")
    )

    script:
    def args   = coptr_map_args ?: ''
    def prefix = output_prefix ?: id
    def prefix2 = output_prefix ?: index_id

    def paired_end = ""
    if ( ! single_end ) {
        paired_end = "--paired"
    }
    """
    INDEX=`find -L ./ -name "*.rev.1.bt2" | sed "s/\\.rev.1.bt2\$//"`
    [ -z "\$INDEX" ] && INDEX=`find -L ./ -name "*.rev.1.bt2l" | sed "s/\\.rev.1.bt2l\$//"`
    [ -z "\$INDEX" ] && echo "Bowtie2 index files not found" 1>&2 && exit 1

    coptr \
        map \
        ${args} ${paired_end} \
        --threads ${task.cpus} \
        \$INDEX \
        fastafolder \
        .

    mv ${prefix}.bam ${prefix}_${prefix2}.bam
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
