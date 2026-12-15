// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LONGSTITCH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        assembly: Path,
        reads: Path,
        command: String,
        span: String?,
        genomesize: String?,
        longmap: String?,
        longstitch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tigmint_ntLink_fasta: file("*.tigmint-ntLink.fa", optional: true),
        tigmint_ntLink_arcs_fasta: file("*.tigmint-ntLink-arks.fa", optional: true),
        ntLink_arcs_fasta: file("*.ntLink-arks.fa", optional: true),
        scaffold_dot: file("*k*.w*.z*.n*.scaffold.dot", optional: true),
        links_scaffolds_dist_gv: file("*k*.w*.z*.ntLink.scaffolds_*.dist.gv", optional: true),
        links_assembly_correspondence_tsv: file("*k*.w*.z*.ntLink.scaffolds_*_l*.assembly_correspondence.tsv", optional: true),
        links_gv: file("*k*.w*.z*.ntLink.scaffolds_*_l*.gv", optional: true),
        links_log: file("*k*.w*.z*.ntLink.scaffolds_*_l*.log", optional: true),
        links_scaffolds: file("*k*.w*.z*.ntLink.scaffolds_*_l*.scaffolds", optional: true),
        links_scaffolds_fa: file("*k*.w*.z*.ntLink.scaffolds_*_l*.scaffolds.fa", optional: true),
        links_checkpoint_tsv: file("*k*.w*.z*.ntLink.scaffolds_*_l*.*.tigpair_checkpoint.tsv", optional: true),
        arcs_tsv: file("*k*.w*.z*.ntLink.scaffolds_*_main.tsv", optional: true),
        arcs_gv: file("*k*.w*.z*.ntLink.scaffolds_*_original.gv", optional: true),
        arcs_checkpoint_tsv: files("*k*.w*.z*.ntLink.scaffolds_*.tigpair_checkpoint.tsv", optional: true),
        arcs_scaffolds_fa: file("*k*.w*.z*.ntLink.scaffolds.fa", optional: true),
        arcs_scaffolds_renamed: file("*k*.w*.z*.ntLink.scaffolds.renamed.fa", optional: true),
        abyss_scaffolds_fa: file("*k*.w*.z*.stitch.abyss-scaffold.fa", optional: true),
        stitch_path: file("*k*.w*.z*.stitch.path", optional: true),
        trimmed_scaffolds_agp: file("*k*.w*.z*.trimmed_scafs.agp", optional: true),
        trimmed_scaffolds_fasta: file("*k*.w*.z*.trimmed_scafs.fa", optional: true),
        trimmed_scaffolds_path: file("*k*.w*.z*.trimmed_scafs.path", optional: true),
        trimmed_scaffolds_tsv: file("*k*.w*.z*.trimmed_scafs.tsv", optional: true),
        verbose_mapping_tsv: file("*k*.w*.z*.verbose_mapping.tsv", optional: true),
        tsv: file("*.k*.w???.tsv", optional: true),
    )

    script:
    // defs need to happen before ifs; https://github.com/nextflow-io/nextflow/issues/804
    def valid_commands = ["run", "tigmint-ntLink-arks", "tigmint-ntLink", "ntLink-arks"] // run is equivalent to tigmint-ntLink
    def valid_longmaps = ["ont", "pb", "hifi"]
    def longmap_val = longmap ? longmap : "ont"
    def arg_longmap = "longmap=${longmap_val}"
    def arg_span = span ? "span=${span}" : ""
    def arg_genomesize = genomesize ? "G=${genomesize}" : ""
    def args = longstitch_args ?: ''
    def prefix = output_prefix ?: id

    if (!valid_longmaps.contains(longmap_val)) {

        error("Unrecognised longmap option. Options: ${valid_longmaps.join(', ')}")
    }
    if (!span && !genomesize) {
        error("longstitch requires either span or genomesize")
    }
    if (!valid_commands.contains(command)) {
        error("Unrecognised command to run longstitch. Options: ${valid_commands.join(', ')}")
    }

    """
    if [[ ${assembly} == *.gz ]]; then
        zcat ${assembly} | fold -w 120 > assembly.fa
    fi

    if [[ ${assembly} == *.fa || ${assembly} == *.fasta ]]; then
        cat ${assembly} | fold -w 120 > assembly.fa
    fi

    if [[ ${reads} == *.fa || ${reads} == *.fasta || ${reads} == *.fq || ${reads} == *.fastq ]]; then
        gzip -c ${reads} > ${reads}.gz
        ln -s ${reads}.gz reads.fq.gz
    fi

    if [[ ${reads} == *.gz ]]; then
        ln -s ${reads} reads.fq.gz
    fi

    longstitch \\
        ${command} \\
        draft=assembly \\
        reads=reads \\
        ${arg_longmap} \\
        ${arg_span} \\
        ${arg_genomesize} \\
        t=${task.cpus} \\
        out_prefix=${prefix} \\
        ${args}

    # ["run", "tigmint-ntLink-arks", "tigmint-ntLink", "ntLink-arks"] // run is equivalent to tigmint-ntLink

    if [ ${command} == "run" || ${command} == "tigmint-ntLink" || ${command} == "tigmint-ntLink-arks" ]; then
        mv  *.tigmint-ntLink.longstitch-scaffolds.fa  ${prefix}.tigmint-ntLink.fa
        sed -i 's/\\(scaffold[0-9]*\\),.*/\\1/' ${prefix}.tigmint-ntLink.fa
    fi

    if [ ${command} == "tigmint-ntLink-arks" ]; then
        mv *.tigmint-ntLink-arks.longstitch-scaffolds.fa ${prefix}.tigmint-ntLink-arks.fa
        sed -i 's/\\(scaffold[0-9]*\\),.*/\\1/' ${prefix}.tigmint-ntLink-arks.fa
    fi

    if [ ${command} == "run" || ${command} == "ntLink-arks"]; then
        mv  *.ntLink-arks.longstitch-scaffolds.fa  ${prefix}.ntLink-arks.fa
        sed -i 's/\\(scaffold[0-9]*\\),.*/\\1/' ${prefix}.ntLink-arks.fa
    fi

    # Rename all outputs from tigmint, ntLinks
    for file in assembly.fa.*; do
        mv \$file \${file/assembly.fa./${prefix}.}
    done
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.{tigmint-ntLink,tigmint-ntLink-arks,ntLink-arks}.fa
    touch ${prefix}.k21.w100.z1000.n_stub.scaffold.dot
    touch ${prefix}.k21.w100.z1000.ntLink.scaffolds_stub.dist.gv
    touch ${prefix}.k21.w100.z1000.ntLink.scaffolds_stub_l1.assembly_correspondence.tsv
    touch ${prefix}.k21.w100.z1000.ntLink.scaffolds_stub_l1.{gv,log}
    touch ${prefix}.k21.w100.z1000.ntLink.scaffolds_stub_l1.scaffolds{,.fa}
    touch ${prefix}.k21.w100.z1000.ntLink.scaffolds_stub_main.tsv
    touch ${prefix}.k21.w100.z1000.ntLink.scaffolds_stub_original.gv
    touch ${prefix}.k21.w100.z1000.ntLink.scaffolds_stub{,_l1}.tigpair_checkpoint.tsv
    touch ${prefix}.k21.w100.z1000.ntLink.scaffolds{,.renamed}.fa
    touch ${prefix}.k21.w100.z1000.stitch.{abyss-scaffold.fa,path}
    touch ${prefix}.k21.w100.z1000.trimmed_scafs.{agp,fa,path,tsv}
    touch ${prefix}.k21.w100.z1000.verbose_mapping.tsv
    touch ${prefix}.k21.w100.tsv
    """
}
