// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KRAKEN2_BUILD {
    tag id
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        library_added_files: Set<Path>,
        seqid2taxid_map: Path?,
        taxonomy_files: Set<Path>,
        cleaning: Boolean,
        kraken2_build_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs library_added_files, "kraken2-database/library/added/"
    stageAs seqid2taxid_map, "kraken2-database/seqid2taxid.map"
    stageAs taxonomy_files, "kraken2-database/taxonomy/"

    output:
    record(
        id: id,
        db: file("kraken2-database", type: 'dir'),
        db_separated: tuple(
            files("kraken2-database/*k2d", includeInputs: true, optional: true),
            file("kraken2-database/*map", includeInputs: true, optional: true),
            files("kraken2-database/library/added/*", includeInputs: true, optional: true),
            files("kraken2-database/taxonomy/*", includeInputs: true, optional: true),
        ),
        unmapped: file("kraken2-database/unmapped*.txt", optional: true),
    )

    script:
    def args = kraken2_build_args ?: ''
    def run_clean = cleaning ? "kraken2-build --clean --db kraken2-database/" : ""
    """
    kraken2-build \\
        --build \\
        ${args} \\
        --threads ${task.cpus} \\
        --db kraken2-database/

    ${run_clean}
    """

    stub:
    def args = kraken2_build_args ?: ''
    def run_clean = cleaning ? "rm -rf kraken2-database/{library,taxonomy,seqid2taxid.map}" : ""
    """
    echo "${args}"
    mkdir -p kraken2-database/
    touch kraken2-database/{hash,opts,taxo}.k2d
    touch kraken2-database/unmapped.txt

    ${run_clean}
    """
}
