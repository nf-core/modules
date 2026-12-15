// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RAGTAG_SCAFFOLD {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        assembly: Path,
        reference: Path,
        exclude: Path?,
        skip: Path?,
        hard_skip: Path?,
        ragtag_scaffold_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs assembly, 'assembly/*'
    stageAs reference, 'reference/*'

    output:
    record(
        id: id,
        corrected_assembly: file("*.fasta.gz"),
        corrected_agp: file("*.agp"),
        corrected_stats: file("*.stats"),
        ragtag_paf: file("*.paf.gz"),
        ragtag_paf_log: file("*.paf.log", optional: true),
        ragtag_delta: file("*.delta.gz", optional: true),
        ragtag_delta_log: file("*.delta.log", optional: true),
        confidence_txt: file("*.confidence.txt"),
    )

    script:
    def args = ragtag_scaffold_args ?: ''
    def prefix = output_prefix ?: id
    def arg_exclude = exclude ? "-e ${exclude}" : ""
    def arg_skip = skip ? "-j ${skip}" : ""
    def arg_hard_skip = hard_skip ? "-J ${hard_skip}" : ""
    """
    if [[ ${assembly} == *.gz ]]
    then
        zcat ${assembly} > assembly.fa
    else
        ln -s ${assembly} assembly.fa
    fi

    if [[ ${reference} == *.gz ]]
    then
        zcat ${reference} > reference.fa
    else
        ln -s ${reference} reference.fa
    fi

    ragtag.py scaffold reference.fa assembly.fa \\
        -o . \\
        -t ${task.cpus} \\
        ${arg_exclude} \\
        ${arg_skip} \\
        ${arg_hard_skip} \\
        ${args} \\
        2>| >( tee ${prefix}.stderr.log >&2 ) \\
        | tee ${prefix}.stdout.log

    for file in ragtag.scaffold.*; do
        mv \$file \${file/ragtag.scaffold/${prefix}}
    done

    gzip *.fasta 2>/dev/null || true
    gzip *.delta 2>/dev/null || true
    gzip *.paf 2>/dev/null || true
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.fasta.gz
    touch ${prefix}.agp
    touch ${prefix}.stats
    echo "" | gzip > ${prefix}.asm.paf.gz
    echo "" | gzip > ${prefix}.asm.delta.gz
    touch ${prefix}.delta.log
    touch ${prefix}.paf.log
    touch ${prefix}.confidence.txt
    """
}
