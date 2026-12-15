// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTQSCREEN_BUILDFROMINDEX {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        indexes: List<Path>,
        genome_names: List<String>
    )

    stage:
    stageAs indexes, "dir*"

    output:
    record(
        id: id,
        database: file("FastQ_Screen_Genomes", type: 'dir'),
    )

    script:
    def dir = "FastQ_Screen_Genomes"
    def folder = indexes.collect { index -> "${index}" }.toList()
    def n_databases = genome_names.size() < folder.size() ? genome_names.size() : folder.size()
    def database = (0..<n_databases).collect { i -> [genome_names[i], folder[i]] }
    def copy_indexes = folder.collect { index -> "cp -r ${index} ${dir}/${index}" }.join(" && ")

    // Folder name and index (within folder) name could be different - use bash to look for index name
    def config = database
        .collect { index -> "########## ${index[0]} \nDATABASE ${index[0]} ${dir}/${index[1]}/${index[1] + '_to_be_replaced'}" }
        .join("\n\n")
        .replace("\n", "\\n")

    """
    mkdir ${dir}
    ${copy_indexes}

    echo "${config}" > fastq_screen.conf
    sed 's/\\\\n/\\n/g' fastq_screen.conf > ${dir}/fastq_screen.conf
    echo "Replace folder name real index name"

    for f in ${folder.join(' ')}
    do
        TO_REPLACE=\${f}_to_be_replaced

        REPLACE_WITH=(\$f"/*.rev.1.bt2")
        REPLACE_WITH=\$(basename \$REPLACE_WITH)
        REPLACE_WITH=\${REPLACE_WITH%%.rev.1.bt2}

        sed "s/\$TO_REPLACE/\$REPLACE_WITH/g" ${dir}/fastq_screen.conf > new_conf.conf
        mv new_conf.conf ${dir}/fastq_screen.conf
    done
    """

    stub:
    def dir = "FastQ_Screen_Genomes"
    """
    mkdir ${dir}
    touch ${dir}/fastq_screen.conf
    """
}
