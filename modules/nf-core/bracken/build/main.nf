// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BRACKEN_BUILD {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        k2d: Set<Path>,
        map: Path,
        library: Set<Path>,
        taxonomy: Set<Path>,
        database_kraken: Set<Path>,
        bracken_build_args: String?
    )

    stage:
    stageAs k2d, "bracken-database/"
    stageAs map, "bracken-database/"
    stageAs library, "bracken-database/library/added/"
    stageAs taxonomy, "bracken-database/taxonomy/"
    stageAs database_kraken, "bracken-database/"

    output:
    record(
        id: id,
        db: file("bracken-database/", includeInputs: true),
        db_separated: tuple(
            files("bracken-database/database*", includeInputs: true),
            files("bracken-database/*k2d", includeInputs: true),
            files("bracken-database/*map", includeInputs: true),
            files("bracken-database/library/added/*", includeInputs: true, optional: true),
            files("bracken-database/taxonomy/*", includeInputs: true),
        ),
    )

    script:
    def args = bracken_build_args ?: ''
    // absolute database path: bracken-build links a pre-computed database.kraken.tsv to database.kraken with the path it was given, which dangles when relative
    """
    bracken-build \\
        ${args} \\
        -t ${task.cpus} \\
        -d "\$PWD/bracken-database/"
    """

    stub:
    def args = bracken_build_args ?: ''
    def read_lengths = (args =~ /(?:^|\s)-l\s*(\d+)/).findAll().collect { m -> m[1] }
    def read_length = read_lengths ? read_lengths.last() : '100'
    """
    mkdir -p bracken-database/
    if [ -e "bracken-database/database.kraken.tsv" ] && [ ! -e "bracken-database/database.kraken" ]; then
        ln -s database.kraken.tsv "bracken-database/database.kraken"
    elif [ ! -e "bracken-database/database.kraken" ]; then
        touch "bracken-database/database.kraken"
    fi
    touch "bracken-database/database${read_length}mers.kraken"
    touch "bracken-database/database${read_length}mers.kmer_distrib"
    """
}
