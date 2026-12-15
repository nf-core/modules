// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BUSCO_BUSCO {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    // Note: one test had to be disabled when switching to Busco 6.0.0, cf https://github.com/nf-core/modules/pull/8781/files
    // Try to restore it when upgrading Busco to a later version
    // Required:    One of genome, proteins, or transcriptome
    // Required:    lineage for checking against, or "auto/auto_prok/auto_euk" for enabling auto-lineage
    // Recommended: BUSCO lineages file - downloads if not set
    // Optional:    BUSCO configuration file
    record(
        id: String,
        fasta: Set<Path>,
        mode: String,
        lineage: String,
        busco_lineages_path: Path?,
        config_file: Path?,
        clean_intermediates: Boolean,
        busco_busco_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fasta, 'tmp_input/*'

    output:
    record(
        id: id,
        batch_summary: file("*-busco.batch_summary.txt"),
        batch_summary_failed: file("*-busco.batch_summary.failed.txt", optional: true),
        short_summaries_txt: files("short_summary.*.txt", optional: true),
        short_summaries_json: files("short_summary.*.json", optional: true),
        log: file("*-busco.log", optional: true),
        full_table: files("*-busco/*/run_*/full_table.tsv", optional: true),
        missing_busco_list: files("*-busco/*/run_*/missing_busco_list.tsv", optional: true),
        single_copy_proteins: files("*-busco/*/run_*/single_copy_proteins.faa", optional: true),
        seq_dir: files("*-busco/*/run_*/busco_sequences", optional: true),
        translated_dir: files("*-busco/*/translated_proteins", optional: true),
        busco_dir: file("*-busco"),
        downloaded_lineages: files("busco_downloads/lineages/*", optional: true),
        single_copy_faa: files("*-busco/*/run_*/busco_sequences/single_copy_busco_sequences/*.faa", optional: true),
        single_copy_fna: files("*-busco/*/run_*/busco_sequences/single_copy_busco_sequences/*.fna", optional: true),
    )

    script:
    if (mode !in ['genome', 'proteins', 'transcriptome']) {
        error("Mode must be one of 'genome', 'proteins', or 'transcriptome'.")
    }
    def args = busco_busco_args ?: ''
    def prefix = output_prefix ?: "${id}-${lineage}"
    def busco_config = config_file ? "--config ${config_file}" : ''
    def busco_lineage = lineage in ['auto', 'auto_prok', 'auto_euk']
        ? lineage.replaceFirst('auto', '--auto-lineage').replaceAll('_', '-')
        : "--lineage_dataset ${lineage}"
    def busco_lineage_dir = busco_lineages_path ? "--download_path ${busco_lineages_path}" : ''
    def intermediate_files = [
        './*-busco/*/auto_lineage',
        './*-busco/*/**/{miniprot,hmmer,.bbtools}_output',
        './*-busco/*/prodigal_output/predicted_genes/tmp/',
        './*-busco/*/tmp/',
    ]
    def clean_cmd = clean_intermediates ? "rm -fr ${intermediate_files.join(' ')}" : ''

    def bbtools_memory_preferred = task.memory * 0.25
    def bbtools_memory_minimum = 120.MB
    def bbtools_memory = bbtools_memory_preferred > bbtools_memory_minimum ? "${bbtools_memory_preferred.toGiga()}g" : "${bbtools_memory_minimum.toMega()}m"
    """
    export BUSCO_BBTOOLS_MEMORY=${bbtools_memory}

    # Fix Augustus for Apptainer
    ENV_AUGUSTUS=/opt/conda/etc/conda/activate.d/augustus.sh
    set +u
    if [ -z "\${AUGUSTUS_CONFIG_PATH}" ] && [ -f "\${ENV_AUGUSTUS}" ]; then
        source "\${ENV_AUGUSTUS}"
    fi
    set -u

    # If the augustus config directory is not writable, then copy to writeable area
    if [ ! -w "\${AUGUSTUS_CONFIG_PATH}" ]; then
        # Create writable tmp directory for augustus
        AUG_CONF_DIR=\$( mktemp -d -p \$PWD )
        cp -r \$AUGUSTUS_CONFIG_PATH/* \$AUG_CONF_DIR
        export AUGUSTUS_CONFIG_PATH=\$AUG_CONF_DIR
        echo "New AUGUSTUS_CONFIG_PATH=\${AUGUSTUS_CONFIG_PATH}"
    fi

    # Ensure the input is uncompressed
    INPUT_SEQS=input_seqs
    mkdir "\$INPUT_SEQS"
    cd "\$INPUT_SEQS"
    for FASTA in ../tmp_input/*; do
        if [ "\${FASTA##*.}" == 'gz' ]; then
            gzip -cdf "\$FASTA" > \$( basename "\$FASTA" .gz )
        else
            ln -s "\$FASTA" .
        fi
    done
    cd ..

    busco \\
        --cpu ${task.cpus} \\
        --in "\$INPUT_SEQS" \\
        --out ${prefix}-busco \\
        --mode ${mode} \\
        ${busco_lineage} \\
        ${busco_lineage_dir} \\
        ${busco_config} \\
        ${args}

    # clean up
    rm -rf "\$INPUT_SEQS"
    ${clean_cmd}
    # find and remove broken symlinks from the cleanup
    find . -xtype l -delete

    # Move files to avoid staging/publishing issues
    grep -v 'Run failed; check logs' ${prefix}-busco/batch_summary.txt > ${prefix}-busco.batch_summary.txt
    mv ${prefix}-busco/*/short_summary.*.{json,txt} . || echo "Short summaries were not available: No genes were found."
    mv ${prefix}-busco/logs/busco.log ${prefix}-busco.log

    if grep -q 'Run failed; check logs' ${prefix}-busco/batch_summary.txt; then
        grep 'Run failed; check logs' ${prefix}-busco/batch_summary.txt > ${prefix}-busco.batch_summary.failed.txt
    fi
    """

    stub:
    def prefix = output_prefix ?: "${id}-${lineage}"
    def fasta_name = "${fasta.toList().first()}".tokenize('/').last().replaceFirst(/\.gz/, '')
    """
    touch ${prefix}-busco.batch_summary.txt
    echo '{}' > short_summary.specific.${lineage}.${prefix}.json
    touch short_summary.specific.${lineage}.${prefix}.txt
    mkdir -p ${prefix}-busco/${fasta_name}/run_${lineage}/busco_sequences
    touch ${prefix}-busco/${fasta_name}/run_${lineage}/full_table.tsv
    """
}
