// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CADDSV_RUN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        variants: Path,
        annotations_dir: Path,
        config: Path?,
        caddsv_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("caddsv_results/scored/*.tsv"),
        formatted_input: file("caddsv_results/input/id_*", optional: true),
        bed: file("caddsv_results/beds/*/*.bed*", optional: true),
        h5: file("caddsv_results/beds/*/*.h5", optional: true),
        raw_scores: file("caddsv_results/beds/*/output/*", optional: true),
        snakemake_log: file("caddsv_results/.snakemake/log/*.snakemake.log", hidden: true, optional: true),
        log: file("caddsv_run_*.log", optional: true),
    )

    script:
    def args = caddsv_run_args ?: ''
    def prefix = output_prefix ?: id
    def is_gz = variants.extension == 'gz'
    def real_ext = is_gz
        ? (variants.baseName.contains('.') ? variants.baseName.replaceFirst(/^.*\./, '') : '')
        : variants.extension
    if (!(real_ext in ['bed', 'tsv'])) {
        error("Unsupported CADD-SV input suffix: ${variants}")
    }
    def run_input = "${prefix}.${real_ext}"

    // TSV input (REF, ALT, [TYPE], [ID]) is only valid in sequence-only mode
    def seqonly_arg = real_ext == 'tsv' && !args.tokenize().contains('--seqonly') ? '--seqonly' : ''
    def config_arg = config ? "--config ${config}" : ""
    // Snakemake sets OMP_NUM_THREADS to a rule's threads (1, as CADD-SV declares
    // none), so on CPU SegmentNT inference would use a single thread. Unknown
    // rule names are ignored by Snakemake, so a renamed rule only loses the
    // speed-up. run_nt_script* exist with --seqresolved, seqonly_* with --seqonly.
    def nt_rules = ['run_nt_script', 'run_nt_script_ref', 'seqonly_run_nt_sample', 'seqonly_run_nt_ref']
    def set_threads = nt_rules.collect { rule -> "${rule}=${task.cpus}" }.join(' ')
    """
    export XDG_CACHE_HOME="\$PWD/.cache"
    export PYTHONNOUSERSITE=1
    export HF_HUB_OFFLINE="\${HF_HUB_OFFLINE:-1}"
    export TRANSFORMERS_OFFLINE="\${TRANSFORMERS_OFFLINE:-1}"

    if ${is_gz}; then
        gzip -cdf "${variants}" > "${run_input}"
    else
        cp -L "${variants}" "${run_input}"
    fi

    # The module environment provides every workflow rule dependency, so the
    # inner Snakemake must not create conda envs or pull rule containers.
    # --drop-metadata: do not record per-job metadata.
    caddsv run "${run_input}" \\
        --annotations-dir "${annotations_dir}" \\
        --output-dir caddsv_results \\
        --threads ${task.cpus} \\
        --no-use-conda \\
        --snakemake-args "--drop-metadata --set-threads ${set_threads}" \\
        ${seqonly_arg} \\
        ${config_arg} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def is_gz = variants.extension == 'gz'
    def real_ext = is_gz
        ? (variants.baseName.contains('.') ? variants.baseName.replaceFirst(/^.*\./, '') : '')
        : variants.extension
    """
    mkdir -p caddsv_results/scored caddsv_results/input caddsv_results/beds/${prefix}/output caddsv_results/.snakemake/log
    touch caddsv_results/input/id_${prefix}.${real_ext}
    touch caddsv_results/.snakemake/log/stub.snakemake.log
    if [ "${real_ext}" = "tsv" ]; then
        printf 'id\\ttype\\tCADD-SV_seqonly_PHRED\\tCADD-SV_seqonly_score\\n' > caddsv_results/scored/${prefix}_seqonly_score.tsv
        touch caddsv_results/beds/${prefix}/${prefix}_seqonly_SB.bed
        touch caddsv_results/beds/${prefix}/${prefix}_seqonly_sample.h5
        touch caddsv_results/beds/${prefix}/output/${prefix}_seqonly_score.tsv
    else
        printf '#chr\\tstart\\tend\\ttype\\tCADD-SV_PHRED\\tCADD-SV_score\\n' > caddsv_results/scored/${prefix}_score.tsv
        touch caddsv_results/beds/${prefix}/${prefix}bed_matrix.bed
        touch caddsv_results/beds/${prefix}/output/${prefix}bed_score100.bed
    fi
    """
}
