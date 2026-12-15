// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BIGSLICE_BIGSLICE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bgc: List<Path>,
        hmmdb: Path,
        export_tsv: Boolean,
        bigslice_bigslice_args: String?,
        bigslice_bigslice_args2: String?,
        output_prefix: String?
    )

    stage:
    stageAs bgc, 'bgc_files/s*/*'

    output:
    record(
        id: id,
        output: file("${prefix}/result", type: 'dir'),
        tsv: file("${prefix}/result/tsv_export", type: 'dir', optional: true),
    )

    script:
    def args = bigslice_bigslice_args ?: ''
    def args2 = bigslice_bigslice_args2 ?: ''
    prefix = output_prefix ?: id
    def sample = id
    def export_tsv_cmd = export_tsv ? "bigslice --export-tsv ${prefix}/result/tsv_export --program_db_folder ${hmmdb} ${args2} ${prefix}" : ''
    """
    mkdir -p input/dataset/${sample} input/taxonomy
    find bgc_files -name '*.gbk' | xargs -I{} cp {} input/dataset/${sample}/

    printf "# dataset_name\\tdataset_path\\ttaxonomy_path\\tdescription\\n" > input/datasets.tsv
    printf "dataset\\tdataset\\ttaxonomy/taxonomy.tsv\\tBGC dataset\\n" >> input/datasets.tsv

    touch input/taxonomy/taxonomy.tsv

    bigslice \\
        ${args} \\
        --num_threads ${task.cpus} \\
        -i input \\
        --program_db_folder ${hmmdb} \\
        ${prefix}

    ${export_tsv_cmd}
    """

    stub:
    def args = bigslice_bigslice_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    mkdir -p ${prefix}/result/tmp/2e555308dfc411186cf012334262f127
    touch ${prefix}/result/data.db
    touch ${prefix}/result/tmp/2e555308dfc411186cf012334262f127/test.fa
    if ${export_tsv}; then
        mkdir -p ${prefix}/result/tsv_export
        touch ${prefix}/result/tsv_export/bgcs.tsv
    fi
    """
}
