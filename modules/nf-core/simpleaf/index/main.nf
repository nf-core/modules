// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

// NOTE because the default indexer, piscem, needs to frequently read and write a large number of intermediate files, if your use case involves the situations where the CPU and storage are not physically connected, we recommend setting `--work-dir /path/to/a/local/dir` or in the `simpleaf_index_args` field, or  `scratch = true`, to avoid runtime issues.
process SIMPLEAF_INDEX {
    tag "${out_id ?: transcript_id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String?,
        genome_fasta: Path?,
        genome_gtf: Path?,
        transcript_id: String?,
        transcript_fasta: Path?,
        probe_id: String?,
        probe_csv: Path?,
        feature_id: String?,
        feature_csv: Path?,
        simpleaf_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: out_id,
        index: file("${prefix}/index", type: 'dir'),
        ref: file("${prefix}/ref", type: 'dir', optional: true),
        t2g: file("${prefix}/ref/{t2g,t2g_3col}.tsv", optional: true),
    )

    script:
    def args = simpleaf_index_args ?: ''
    def (sel_id, seq_inputs) = input_args(genome_fasta, genome_gtf, transcript_fasta, probe_csv, feature_csv, id, transcript_id, probe_id, feature_id)
    // Output id needs to correspond to the input used
    out_id = sel_id
    prefix = output_prefix ?: out_id
    """
    # export required var
    export ALEVIN_FRY_HOME=.

    # set maximum number of file descriptors for temp files
    ulimit -n 2048

    # prep simpleaf
    simpleaf set-paths

    # run simpleaf index
    simpleaf \\
        index \\
        --threads ${task.cpus} \\
        ${seq_inputs} \\
        ${args} \\
        -o ${prefix}
    """

    stub:
    // upstream: meta = meta ? meta : [id: 'stub'] (meta is input[0]'s, i.e. id here)
    out_id = id ?: 'stub'
    prefix = output_prefix ?: out_id

    """
    mkdir -p ${prefix}/index
    mkdir -p ${prefix}/ref
    touch ${prefix}/index/piscem_idx_cfish.json
    touch ${prefix}/index/piscem_idx_ver.json
    touch ${prefix}/index/piscem_idx.ectab
    touch ${prefix}/index/piscem_idx.ssi
    touch ${prefix}/index/piscem_idx.ssi.mphf
    touch ${prefix}/ref/t2g_3col.tsv
    touch ${prefix}/ref/roers_ref.fa
    """
}

def input_args(genome_fasta: Path?, genome_gtf: Path?, transcript_fasta: Path?, probe_csv: Path?, feature_csv: Path?, id: String?, transcript_id: String?, probe_id: String?, feature_id: String?) -> Tuple {
    // check if all null
    if (!genome_fasta && !genome_gtf && !transcript_fasta && !probe_csv && !feature_csv) {
        error("No valid input provided; please provide either a genome fasta + gtf set or a transcript fasta file.")
    }

    if (feature_csv) {
        return tuple(feature_id, "--feature-csv ${feature_csv}")
    }
    else if (probe_csv) {
        return tuple(probe_id, "--probe-csv ${probe_csv}")
    }
    else if (transcript_fasta) {
        return tuple(transcript_id, "--ref-seq ${transcript_fasta}")
    }
    else if (genome_fasta && genome_gtf) {
        return tuple(id, "--fasta ${genome_fasta} --gtf ${genome_gtf}")
    }
    else {
        error("No valid input provided; please provide one of the followings: (i) a genome fasta + gtf set, (ii) a transcript fasta file, (iii) a probes csv file (iv) a features csv file.")
        // not reached: error() stops the task; the typed return type needs a value on every branch
        return tuple(null, "")
    }
}
