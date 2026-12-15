// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MOBSUITE_CLUSTER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        mobtyper_report: Path,
        taxonomy: Path,
        ref_cluster: Path?,
        ref_fasta: Path?,
        taxa_sqlite: Path,
        mobsuite_cluster_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs ref_cluster, 'ref/*'
    stageAs ref_fasta, 'ref/*'
    stageAs taxa_sqlite, 'taxa/*'

    output:
    record(
        id: id,
        clusters: file("${prefix}/clusters.txt"),
        fasta: file("${prefix}/references_updated.fasta"),
        mash: file("${prefix}/references_updated.fasta.msh"),
        blastdb: files("${prefix}/references_updated.fasta.n*"),
    )

    script:
    if (!ref_cluster != !ref_fasta) {
        error("ref_cluster and ref_fasta must be provided together (update mode) or both omitted (build mode)")
    }
    def args = mobsuite_cluster_args ?: ''
    prefix = output_prefix ?: id
    def mode = ref_cluster ? 'update' : 'build'
    def ref_cluster_cmd = ref_cluster ? "--ref_cluster_file ${ref_cluster}" : ''
    def ref_fasta_cmd = ref_fasta ? "--ref_fasta_file ${ref_fasta}" : ''
    def is_compressed = fasta.name.endsWith(".gz") ? true : false
    def fasta_name = fasta.name.replace(".gz", "")
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    mkdir -p db
    ln -s ../${taxa_sqlite} db/taxa.sqlite

    mob_cluster \\
        --mode ${mode} \\
        --infile ${fasta_name} \\
        --mob_typer_file ${mobtyper_report} \\
        --taxonomy ${taxonomy} \\
        ${ref_cluster_cmd} \\
        ${ref_fasta_cmd} \\
        --database_directory db \\
        --num_threads ${task.cpus} \\
        --outdir ${prefix} \\
        ${args}

    [ -s ${prefix}/clusters.txt ] || { echo "mob_cluster failed, see log above" >&2; exit 1; }
    """

    stub:
    if (!ref_cluster != !ref_fasta) {
        error("ref_cluster and ref_fasta must be provided together (update mode) or both omitted (build mode)")
    }
    def args = mobsuite_cluster_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    mkdir -p ${prefix}
    touch ${prefix}/clusters.txt
    touch ${prefix}/references_updated.fasta
    touch ${prefix}/references_updated.fasta.msh
    touch ${prefix}/references_updated.fasta.ndb
    touch ${prefix}/references_updated.fasta.nhr
    touch ${prefix}/references_updated.fasta.nin
    touch ${prefix}/references_updated.fasta.njs
    touch ${prefix}/references_updated.fasta.not
    touch ${prefix}/references_updated.fasta.nsq
    touch ${prefix}/references_updated.fasta.ntf
    touch ${prefix}/references_updated.fasta.nto
    """
}
