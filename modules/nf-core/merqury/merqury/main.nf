// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MERQURY_MERQURY {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        meryl_db: List<Path>,
        assembly: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        assembly_only_kmers_bed: file("*_only.bed"),
        assembly_only_kmers_wig: file("*_only.wig"),
        stats: file("*.completeness.stats"),
        dist_hist: file("*.dist_only.hist"),
        spectra_cn_fl_png: files("*.spectra-cn.fl.png", optional: true),
        spectra_cn_hist: file("*.spectra-cn.hist"),
        spectra_cn_ln_png: files("*.spectra-cn.ln.png"),
        spectra_cn_st_png: files("*.spectra-cn.st.png", optional: true),
        spectra_asm_fl_png: file("*.spectra-asm.fl.png", optional: true),
        spectra_asm_hist: file("*.spectra-asm.hist"),
        spectra_asm_ln_png: file("*.spectra-asm.ln.png"),
        spectra_asm_st_png: file("*.spectra-asm.st.png", optional: true),
        assembly_qv: file("${prefix}.qv"),
        scaffold_qv: file("${prefix}.*.qv"),
        read_ploidy: file("*.hist.ploidy"),
        hapmers_blob_png: file("*.hapmers.blob.png", optional: true),
    )

    script:
    // def args = task.ext.args ?: ''
    prefix = output_prefix ?: id
    """
    # Nextflow changes the container --entrypoint to /bin/bash (container default entrypoint: /usr/local/env-execute)
    # Check for container variable initialisation script and source it.
    if [ -f "/usr/local/env-activate.sh" ]; then
        set +u  # Otherwise, errors out because of various unbound variables
        . "/usr/local/env-activate.sh"
        set -u
    fi
    # limit meryl to use the assigned number of cores.
    export OMP_NUM_THREADS=${task.cpus}

    merqury.sh \\
        ${meryl_db.join(' ')} \\
        ${assembly} \\
        ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}_only.bed
    touch ${prefix}_only.wig
    touch ${prefix}.completeness.stats
    touch ${prefix}.dist_only.hist
    touch ${prefix}.spectra-cn.fl.png
    touch ${prefix}.spectra-cn.hist
    touch ${prefix}.spectra-cn.ln.png
    touch ${prefix}.spectra-cn.st.png
    touch ${prefix}.spectra-asm.fl.png
    touch ${prefix}.spectra-asm.hist
    touch ${prefix}.spectra-asm.ln.png
    touch ${prefix}.spectra-asm.st.png
    touch ${prefix}.qv
    touch ${prefix}.${prefix}.qv
    touch ${prefix}.hist.ploidy
    """
}
