nextflow.enable.types = true

process EUKCC_SINGLE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db: Path,
        genomes: List<Path>?,
        use_placement: Path?,
        eukcc_single_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs genomes, 'genomes/*'

    output:
    record(
        id: id,
        tsv: file("${prefix}/eukcc.tsv"),
        log: file("${prefix}/eukcc.log"),
        savestate: file("${prefix}/savestate.json.gz"),
        marker_table: file("${prefix}/scmg_marker_table.csv.gz", optional: true),
        workdir: file("${prefix}/workdir", type: 'dir', optional: true),
    )

    script:
    def args = eukcc_single_args ?: ''
    prefix = output_prefix ?: id
    def genomes_arg = genomes ? genomes.collect { genome -> "--genomes \"${genome}\"" }.join(' ') : ''
    def use_placement_arg = use_placement ? "--use_placement \"${use_placement}\"" : ''
    """
    eukcc \\
        single \\
        ${args} \\
        ${genomes_arg} \\
        ${use_placement_arg} \\
        --db "${db}" \\
        --threads ${task.cpus} \\
        --out "${prefix}" \\
        "${fasta}"
    """

    stub:
    def args = eukcc_single_args ?: ''
    prefix = output_prefix ?: id
    """
    mkdir "${prefix}"
    printf "fasta\\tcompleteness\\tcontamination\\tncbi_lng\\tncbi_lng_names\\n" > "${prefix}/eukcc.tsv"
    touch "${prefix}/eukcc.log"
    echo "" | gzip > "${prefix}/savestate.json.gz"
    ${args.contains('--extra') ? "echo \"\" | gzip > \"${prefix}/scmg_marker_table.csv.gz\"" : ''}
    ${args.contains('--keep') ? "mkdir \"${prefix}/workdir\"" : ''}
    """
}
