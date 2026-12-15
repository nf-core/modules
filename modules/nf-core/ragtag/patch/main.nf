// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RAGTAG_PATCH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        target: Path,
        query: Path,
        exclude: Path?,
        skip: Path?,
        ragtag_patch_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs target, 'target/*'
    stageAs query, 'query/*'

    output:
    record(
        id: id,
        patch_fasta: file("*.patch.fasta"),
        patch_agp: file("*.patch.agp"),
        patch_components_fasta: file("*.comps.fasta"),
        assembly_alignments: files("*.ragtag.patch.asm.*", optional: true),
        target_splits_agp: file("*.ctg.agp"),
        target_splits_fasta: file("*.ctg.fasta"),
        qry_rename_agp: file("*.rename.agp", optional: true),
        qry_rename_fasta: file("*.rename.fasta", optional: true),
        stderr: file("*.patch.err"),
    )

    script:
    def prefix = output_prefix ?: id
    def args = ragtag_patch_args ?: ""
    def arg_exclude = exclude ? "-e ${exclude}" : ""
    def arg_skip = skip ? "-j ${skip}" : ""
    """
    if [[ ${target} == *.gz ]]
    then
        zcat ${target} > target.fa
    else
        ln -s ${target} target.fa
    fi

    if [[ ${query} == *.gz ]]
    then
        zcat ${query} > query.fa
    else
        ln -s ${query} query.fa
    fi

    tail -F ${prefix}/ragtag.patch.err >&2 &
    tailpid=\$!
    ragtag.py patch target.fa query.fa \\
        -o "${prefix}" \\
        -t ${task.cpus} \\
        ${arg_exclude} \\
        ${arg_skip} \\
        ${args} \\
        2>| >( tee ${prefix}.stderr.log >&2 ) \\
         | tee ${prefix}.stdout.log

    kill -TERM "\$tailpid"

    mv ${prefix}/ragtag.patch.agp ${prefix}.patch.agp
    mv ${prefix}/ragtag.patch.fasta ${prefix}.patch.fasta
    mv ${prefix}/ragtag.patch.comps.fasta ${prefix}.comps.fasta
    mv ${prefix}/ragtag.patch.ctg.agp ${prefix}.ctg.agp
    mv ${prefix}/ragtag.patch.ctg.fasta ${prefix}.ctg.fasta
    if [ -f ${prefix}/ragtag.patch.rename.agp ]; then
        mv ${prefix}/ragtag.patch.rename.agp ${prefix}.rename.agp
    fi

    if [ -f ${prefix}/ragtag.patch.rename.fasta ]; then
        mv ${prefix}/ragtag.patch.rename.fasta ${prefix}.rename.fasta
    fi
    mv ${prefix}/ragtag.patch.err ${prefix}.patch.err
    # Move the assembly files from prefix folder, and add prefix
    for alignment_file in \$(ls ${prefix}/ragtag.patch.asm.*);
        do
            mv "\$alignment_file" "\${alignment_file/${prefix}\\//${prefix}_}"
        done
    """

    stub:
    def prefix = output_prefix ?: id
    def _args = ragtag_patch_args ?: ""
    def _arg_exclude = exclude ? "-e ${exclude}" : ""
    def _arg_skip = skip ? "-j ${skip}" : ""
    """
    touch ${prefix}.patch.agp
    touch ${prefix}.patch.fasta
    touch ${prefix}.comps.fasta
    touch ${prefix}.ctg.agp
    touch ${prefix}.ctg.fasta
    touch ${prefix}.rename.agp
    touch ${prefix}.rename.fasta
    touch ${prefix}.ragtag.patch.asm.1
    touch ${prefix}.patch.err
    """
}
