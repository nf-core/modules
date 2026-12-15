// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FCS_FCSADAPTOR {
    tag id
    label 'process_low'

    container 'docker.io/ncbi/fcs-adaptor:0.5.0'

    input:
    record(
        id: String,
        assembly: Path,
        fcs_fcsadaptor_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cleaned_assembly: file("*.cleaned_sequences.fa.gz", optional: true),
        adaptor_report: file("*.fcs_adaptor_report.txt"),
        log: file("*.fcs_adaptor.log"),
        pipeline_args: file("*.pipeline_args.yaml"),
        skipped_trims: file("*.skipped_trims.jsonl"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("FCS_FCSADAPTOR module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = fcs_fcsadaptor_args ?: '--prok' // --prok || --euk
    def prefix = output_prefix ?: id
    """
    # To avoid permanentFail: See https://github.com/ncbi/fcs/issues/42
    sed -E 's/^(>[^[:space:]]+).*/\\1/'  \\
        <(gzip -cdf ${assembly}) \\
        > ${prefix}.id.only.fasta

    av_screen_x \\
        -o output/ \\
        ${args} \\
        ${prefix}.id.only.fasta

    # compress and/or rename files with prefix
    num_contamination_lines=\$(cat "output/fcs_adaptor_report.txt" | wc -l)
    if [[ \$num_contamination_lines -gt 1 ]]; then
        find output/cleaned_sequences/  -type f ! -name "*.gz" -exec gzip {} \\;
        cp output/cleaned_sequences/*     "${prefix}.cleaned_sequences.fa.gz"
    fi
    cp "output/fcs_adaptor_report.txt"    "${prefix}.fcs_adaptor_report.txt"
    cp "output/fcs_adaptor.log"           "${prefix}.fcs_adaptor.log"
    cp "output/pipeline_args.yaml"        "${prefix}.pipeline_args.yaml"
    cp "output/skipped_trims.jsonl"       "${prefix}.skipped_trims.jsonl"
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("FCS_FCSADAPTOR module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.fcs_adaptor_report.txt
    touch ${prefix}.fcs_adaptor.log
    touch ${prefix}.pipeline_args.yaml
    touch ${prefix}.skipped_trims.jsonl
    """
}
