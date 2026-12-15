// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LINKS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        assembly: Path,
        reads: List<Path>,
        links_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        log: file("*.log"),
        pairing_distribution: file("*.pairing_distribution.csv", optional: true),
        pairing_issues: file("*.pairing_issues"),
        scaffolds_csv: file("*.scaffolds"),
        scaffolds_fasta: file("*.scaffolds.fa"),
        bloom: file("*.bloom"),
        scaffolds_graph: file("*.gv"),
        assembly_correspondence: file("*.assembly_correspondence.tsv"),
        simplepair_checkpoint: file("*.simplepair_checkpoint.tsv", optional: true),
        tigpair_checkpoint: file("*.tigpair_checkpoint.tsv"),
    )

    script:
    def prefix = output_prefix ?: id
    // Currently LINKS does not support more than 4 threads
    def ncpu = "${task.cpus}".toInteger()
    def nthreads = ncpu < 4 ? ncpu : 4
    def args = links_args ?: ""
    """
    if [[ ${assembly} == *.gz ]];
    then
        gzip -dc ${assembly} > assembly.fa
    else
        ln -s ${assembly} assembly.fa
    fi

    for read_file in ${reads.join(' ')};
        do
            if [[ \$read_file == *.gz ]];
            then
                gzip -dc \$read_file > \$(basename \$read_file .gz)
                echo \$(basename \$read_file .gz) >> readfile.fof
            else
                echo \$read_file >> readfile.fof
            fi
        done

    LINKS -f assembly.fa \\
        -s readfile.fof \\
        -j ${nthreads} \\
        -b ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.log
    touch ${prefix}.pairing_distribution.csv
    touch ${prefix}.pairing_issues
    touch ${prefix}.scaffolds
    touch ${prefix}.scaffolds.fa
    touch ${prefix}.bloom
    touch ${prefix}.gv
    touch ${prefix}.assembly_correspondence.tsv
    touch ${prefix}.simplepair_checkpoint.tsv
    touch ${prefix}.tigpair_checkpoint.tsv
    """
}
