// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RGI_BWT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        card: Path,
        wildcard: Path?,
        rgi_bwt_args: String?,
        rgi_bwt_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json"),
        tsv: files("*.txt"),
        tmp: file("temp/", type: 'dir'),
    )

    script:
    // This customizes the command: rgi load
    def args = rgi_bwt_args ?: ''
    // This customizes the command: rgi main
    def args2 = rgi_bwt_args2 ?: ''
    def prefix = output_prefix ?: id
    def read_one = reads[0]
    def read_two_cmd = reads.size() > 1 ? "--read_two ${reads[1]}" : ""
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
    DB_VERSION=\$(ls ${card}/card_database_*_all.fasta | sed "s/${card}\\/card_database_v\\([0-9].*[0-9]\\).*/\\1/")

    rgi \\
        load \\
        ${args} \\
        --local \\
        --card_json ${card}/card.json \\
        --debug \\
        --card_annotation ${card}/card_database_v\$DB_VERSION.fasta \\
        --card_annotation_all_models ${card}/card_database_v\$DB_VERSION\\_all.fasta \\
        ${load_wildcard}

    rgi \\
        bwt \\
        ${args2} \\
        --local \\
        --threads ${task.cpus} \\
        --output_file ${prefix} \\
        --read_one ${read_one} \\
        ${read_two_cmd}

    mkdir temp/
    for FILE in *.xml *.fsa *.{nhr,nin,nsq} *.draft *.potentialGenes *{variant,rrna,protein,predictedGenes,overexpression,homolog}.json; do [[ -e \$FILE ]] && mv \$FILE temp/; done

    """

    stub:
    """
    mkdir -p temp
    touch test.json
    touch test.txt

    DB_VERSION=stub_version
    """
}
