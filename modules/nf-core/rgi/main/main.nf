// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RGI_MAIN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        card: Path,
        wildcard: Path?,
        rgi_main_args: String?,
        rgi_main_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("${prefix}.json"),
        tsv: file("${prefix}.txt"),
        tmp: file("temp/", type: 'dir'),
        tool_version: env('RGI_VERSION'),
        db_version: env('DB_VERSION'),
    )

    script:
    def args = rgi_main_args ?: ''
    // This customizes the command: rgi load
    def args2 = rgi_main_args2 ?: ''
    // This customizes the command: rgi main
    prefix = output_prefix ?: id
    def load_wildcard = ""

    if (wildcard) {
        load_wildcard = """ \\
            --wildcard_annotation ${wildcard}/wildcard_database_v\$DB_VERSION.fasta \\
            --wildcard_annotation_all_models ${wildcard}/wildcard_database_v\$DB_VERSION\\_all.fasta \\
            --wildcard_index ${wildcard}/wildcard/index-for-model-sequences.txt \\
            --amr_kmers ${wildcard}/wildcard/all_amr_61mers.txt \\
            --kmer_database ${wildcard}/wildcard/61_kmer_db.json \\
            --kmer_size 61
        """
    }

    """
    export MPLCONFIGDIR=\$PWD
    DB_VERSION=\$(ls ${card}/card_database_*_all.fasta | sed "s/${card}\\/card_database_v\\([0-9].*[0-9]\\).*/\\1/")

    rgi \\
        load \\
        ${args} \\
        --card_json ${card}/card.json \\
        --debug --local \\
        --card_annotation ${card}/card_database_v\$DB_VERSION.fasta \\
        --card_annotation_all_models ${card}/card_database_v\$DB_VERSION\\_all.fasta \\
        ${load_wildcard}

    rgi \\
        main \\
        ${args2} \\
        --threads ${task.cpus} \\
        --output_file ${prefix} \\
        --input_sequence ${fasta}

    mkdir temp/
    for FILE in *.xml *.fsa *.{nhr,nin,nsq} *.draft *.potentialGenes *{variant,rrna,protein,predictedGenes,overexpression,homolog}.json; do [[ -e \$FILE ]] && mv \$FILE temp/; done

    RGI_VERSION=\$(rgi main --version)
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p temp
    touch ${prefix}.json
    touch ${prefix}.txt

    RGI_VERSION=\$(rgi main --version)
    DB_VERSION=stub_version
    """
}
