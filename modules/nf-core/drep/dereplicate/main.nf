// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DREP_DEREPLICATE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastas: Set<Path>,
        drep_work: Path?,
        drep_dereplicate_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fastas, 'input_fastas/*'
    stageAs drep_work, 'drep_work/'

    output:
    record(
        id: id,
        fastas: files("dereplicated_genomes/*"),
        summary_tables: files("data_tables/*.csv"),
        figures: files("figures/*pdf"),
        log: file("logger.log")
    )

    script:
    def args = drep_dereplicate_args ?: ''
    """
    if [[ ! -d drep_work/ ]]; then
        mkdir drep_work/
    fi

    find -L input_fastas/ -type f > fastas_paths.txt

    dRep \\
        dereplicate \\
        drep_work/ \\
        -p ${task.cpus} \\
        -g fastas_paths.txt \\
        ${args} \\

    ## We copy the output files to copies to ensure we don't break an already
    ## existing drep_work/ from an upstream dRep module (e.g. compare)
    mkdir dereplicated_genomes/ figures/ data_tables
    cp drep_work/dereplicated_genomes/* dereplicated_genomes/
    cp drep_work/figures/* figures/
    cp drep_work/data_tables/* data_tables/
    cp drep_work/log/logger.log logger.log
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir ${prefix}/
    mkdir -p dereplicated_genomes/ figures/ data_tables/
    touch dereplicated_genomes/{test1,test2}.fasta
    touch figures/{Clustering_scatterplots,Cluster_scoring,Primary_clustering_dendrogram,Secondary_clustering_dendrograms,Winning_genomes}.pdf
    touch data_tables/{Bdb,Cdb,Chdb,Mdb,Ndb,Sdb,Wdb,Widb}.csv
    touch logger.log
    """
}
