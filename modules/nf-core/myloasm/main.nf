// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MYLOASM {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        myloasm_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file(prefix, type: 'dir'),
        contigs: file("${prefix}/${prefix}.assembly_primary.fa.gz"),
        gfa: file("${prefix}/${prefix}.final_contig_graph.gfa.gz"),
        contigs_alt: file("${prefix}/alternate_assemblies/${prefix}.assembly_alternate.fa.gz"),
        contigs_dup: file("${prefix}/alternate_assemblies/${prefix}.duplicated_contigs.fa.gz"),
        mapping: file("${prefix}/3-mapping/${prefix}.map_to_unitigs.paf.gz"),
        log: files("${prefix}/*.log"),
    )

    script:
    def args = myloasm_args ?: ''
    prefix = output_prefix ?: id
    """
    myloasm \\
        ${reads} \\
        -o ${prefix} \\
        -t ${task.cpus} \\
        ${args}

    find "${prefix}" \\( -name "*.fa" -o -name "*.gfa" -o -name "*.edges" -o -name "*.paf.gz" \\) -type f | while read file; do
        dirname=\$(dirname "\${file}")
        basename=\$(basename "\${file}")
        mv "\$file" "\${dirname}/${prefix}.\${basename}"
        gzip \${dirname}/${prefix}.\${basename}
    done
    """

    stub:
    def args = myloasm_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    mkdir -p ${prefix}/alternate_assemblies
    mkdir -p ${prefix}/3-mapping
    echo "" | gzip > ${prefix}/${prefix}.assembly_primary.fa.gz
    echo "" | gzip > ${prefix}/${prefix}.final_contig_graph.gfa.gz
    echo "" | gzip > ${prefix}/alternate_assemblies/${prefix}.assembly_alternate.fa.gz
    echo "" | gzip > ${prefix}/alternate_assemblies/${prefix}.duplicated_contigs.fa.gz
    echo "" | gzip > ${prefix}/3-mapping/${prefix}.map_to_unitigs.paf.gz
    touch ${prefix}/myloasm_1.log
    """
}
