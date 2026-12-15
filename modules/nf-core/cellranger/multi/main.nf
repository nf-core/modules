// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLRANGER_MULTI {
    tag id
    label 'process_high'

    container "quay.io/nf-core/cellranger:10.1.0"

    input:
    record(
        id: String,
        gex_fastqs: List<Path>?,
        vdj_fastqs: List<Path>?,
        ab_fastqs: List<Path>?,
        beam_fastqs: List<Path>?,
        cmo_fastqs: List<Path>?,
        crispr_fastqs: List<Path>?,
        gex_reference: Path?,
        vdj_t_fastqs: List<Path>?,
        vdj_t_gd_fastqs: List<Path>?,
        vdj_b_fastqs: List<Path>?,
        gex_frna_probeset: Path?,
        gex_targetpanel: Path?,
        vdj_reference: Path?,
        vdj_primer_index: Path?,
        fb_reference: Path?,
        beam_antigen_panel: Path?,
        beam_control_panel: Path?,
        cmo_reference: Path?,
        cmo_barcodes: Path?,
        cmo_barcode_assignment: Path?,
        frna_sampleinfo: Path?,
        ocm_barcodes: Path?,
        gex_fastq_id: String?,
        vdj_fastq_id: String?,
        ab_fastq_id: String?,
        beam_fastq_id: String?,
        cmo_fastq_id: String?,
        crispr_fastq_id: String?,
        vdj_t_fastq_id: String?,
        vdj_t_gd_fastq_id: String?,
        vdj_b_fastq_id: String?,
        gex_options: Map<String, String>?,
        vdj_options: Map<String, String>?,
        ab_options: Map<String, String>?,
        beam_options: Map<String, String>?,
        cmo_options: Map<String, String>?,
        crispr_options: Map<String, String>?,
        vdj_t_options: Map<String, String>?,
        vdj_t_gd_options: Map<String, String>?,
        vdj_b_options: Map<String, String>?,
        skip_renaming: Boolean,
        cellranger_multi_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs gex_fastqs, "fastqs/gex/fastq_???/*"
    stageAs vdj_fastqs, "fastqs/vdj/fastq_???/*"
    stageAs ab_fastqs, "fastqs/ab/fastq_???/*"
    stageAs beam_fastqs, "fastqs/beam/fastq_???/*"
    stageAs cmo_fastqs, "fastqs/cmo/fastq_???/*"
    stageAs crispr_fastqs, "fastqs/crispr/fastq_???/*"
    stageAs gex_reference, "references/gex/*"
    stageAs vdj_t_fastqs, "fastqs/vdj_t/fastq_???/*"
    stageAs vdj_t_gd_fastqs, "fastqs/vdj_t_gd/fastq_???/*"
    stageAs vdj_b_fastqs, "fastqs/vdj_b/fastq_???/*"
    stageAs gex_frna_probeset, "references/gex/probeset/*"
    stageAs gex_targetpanel, "references/gex/targetpanel/*"
    stageAs vdj_reference, "references/vdj/*"
    stageAs vdj_primer_index, "references/vdj/primers/*"
    stageAs fb_reference, "references/fb/*"
    stageAs beam_antigen_panel, "references/beam/panel/antigens/*"
    stageAs beam_control_panel, "references/beam/panel/controls/*"
    stageAs cmo_reference, "references/cmo/*"
    stageAs cmo_barcodes, "references/cmo/barcodes/*"
    stageAs cmo_barcode_assignment, "references/cmo/sample_barcode_assignment/*"
    stageAs frna_sampleinfo, "references/frna/*"
    stageAs ocm_barcodes, "references/ocm/barcodes/*"

    output:
    record(
        id: id,
        config: file("cellranger_multi_config.csv"),
        outs: files("**/outs/**"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("CELLRANGER_MULTI module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }

    def args = cellranger_multi_args ?: ''
    def prefix = output_prefix ?: id
    def fb_reference_path = fb_reference ? "${fb_reference}" : ''

    def config_content = multiConfig(
        gex_fastq_id,
        gex_options,
        vdj_fastq_id,
        vdj_options,
        ab_fastq_id,
        ab_options,
        beam_fastq_id,
        cmo_fastq_id,
        cmo_options,
        crispr_fastq_id,
        crispr_options,
        gex_reference,
        gex_frna_probeset,
        gex_targetpanel,
        vdj_reference,
        vdj_primer_index,
        fb_reference,
        beam_antigen_panel,
        beam_control_panel,
        cmo_reference,
        cmo_barcodes,
        cmo_barcode_assignment,
        frna_sampleinfo,
        ocm_barcodes,
        vdj_t_fastq_id,
        vdj_t_options,
        vdj_t_gd_fastq_id,
        vdj_t_gd_options,
        vdj_b_fastq_id,
        vdj_b_options,
    )
    """
    #
    # Symlink FASTQs into fastq_all/, maintaining R1/R2 lane-pairing order.
    # skip_renaming=false (default): rename to Cell Ranger convention \${prefix}_S1_L00N_R[12]_001.fastq.gz
    # skip_renaming=true:           keep original filenames as-is
    #
    mkdir -p fastq_all/{gex,vdj,vdj_t,vdj_t_gd,vdj_b,ab,beam,cmo,crispr}

    for modality in gex vdj vdj_t vdj_t_gd vdj_b ab beam cmo crispr; do
        # absent modalities are not staged; skip them so find does not fail under pipefail
        [ -d "fastqs/\${modality}" ] || continue
        lane=1
        n_fastq_dirs=\$(find fastqs/\${modality} -maxdepth 1 -type d -name "fastq_*" | wc -l)
        if [ \$((n_fastq_dirs % 2)) -ne 0 ]; then
            echo "ERROR: Found an odd number (\${n_fastq_dirs}) of staged FASTQ files for modality '\${modality}'. Expected R1/R2 pairs." >&2
            exit 1
        fi
        while IFS= read -r -d '' r1_dir && IFS= read -r -d '' r2_dir; do
            if [ "${skip_renaming}" = "true" ]; then
                r1=\$(find "\${r1_dir}" -maxdepth 1 -name "*.fastq.gz" | head -1)
                r2=\$(find "\${r2_dir}" -maxdepth 1 -name "*.fastq.gz" | head -1)
                [ -z "\${r1}" ] || [ -z "\${r2}" ] && continue
                ln -sf "\$(readlink -f "\${r1}")" "fastq_all/\${modality}/\$(basename "\${r1}")"
                ln -sf "\$(readlink -f "\${r2}")" "fastq_all/\${modality}/\$(basename "\${r2}")"
            else
                r1=\$(find "\${r1_dir}" -maxdepth 1 -name "*_R1_*.fastq.gz" | head -1)
                r2=\$(find "\${r2_dir}" -maxdepth 1 -name "*_R2_*.fastq.gz" | head -1)
                [ -z "\${r1}" ] || [ -z "\${r2}" ] && continue

                r1_base="\$(basename "\${r1}")"
                r2_base="\$(basename "\${r2}")"
                if [ "\${r1_base%_R1_*}_R2_\${r1_base##*_R1_}" != "\${r2_base}" ]; then
                    echo "ERROR: R1 and R2 basenames do not match except for R1/R2 replacement." >&2
                    echo "       R1: \${r1_base}" >&2
                    echo "       R2: \${r2_base}" >&2
                    exit 1
                fi

                ln -sf "\$(readlink -f "\${r1}")" "fastq_all/\${modality}/${prefix}_S1_L\$(printf %03d \${lane})_R1_001.fastq.gz"
                ln -sf "\$(readlink -f "\${r2}")" "fastq_all/\${modality}/${prefix}_S1_L\$(printf %03d \${lane})_R2_001.fastq.gz"
            fi
            lane=\$((lane + 1))
        done < <(find fastqs/\${modality} -maxdepth 1 -type d -name "fastq_*" | sort | xargs -n1 printf '%s\\0')
    done

    #
    # Copy fb_reference to avoid symlink corruption
    # Cell Ranger writes to this file during validation, which corrupts the symlinked original
    #
    if [ -n "${fb_reference_path}" ] && [ -f "${fb_reference_path}" ]; then
        cp "${fb_reference_path}" "fb_reference_copy.csv"
    fi

    cat > cellranger_multi_config.csv <<-CONFIG_EOF
    ${config_content}
    CONFIG_EOF

    cellranger multi \\
        --id=${prefix} \\
        --csv=cellranger_multi_config.csv \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga()} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def config_content = multiConfig(
        gex_fastq_id,
        gex_options,
        vdj_fastq_id,
        vdj_options,
        ab_fastq_id,
        ab_options,
        beam_fastq_id,
        cmo_fastq_id,
        cmo_options,
        crispr_fastq_id,
        crispr_options,
        gex_reference,
        gex_frna_probeset,
        gex_targetpanel,
        vdj_reference,
        vdj_primer_index,
        fb_reference,
        beam_antigen_panel,
        beam_control_panel,
        cmo_reference,
        cmo_barcodes,
        cmo_barcode_assignment,
        frna_sampleinfo,
        ocm_barcodes,
        vdj_t_fastq_id,
        vdj_t_options,
        vdj_t_gd_fastq_id,
        vdj_t_gd_options,
        vdj_b_fastq_id,
        vdj_b_options,
    )
    """
    mkdir -p "${prefix}/outs/"
    touch ${prefix}/outs/fake_file.txt
    echo -n "" >> ${prefix}/outs/fake_file.txt

    cat > cellranger_multi_config.csv <<-CONFIG_EOF
    ${config_content}
    CONFIG_EOF
    """
}

// Shared by script and stub so that stub runs emit the real config
def multiConfig(
    gex_fastq_id: String?,
    gex_options: Map<String, String>?,
    vdj_fastq_id: String?,
    vdj_options: Map<String, String>?,
    ab_fastq_id: String?,
    ab_options: Map<String, String>?,
    beam_fastq_id: String?,
    cmo_fastq_id: String?,
    cmo_options: Map<String, String>?,
    crispr_fastq_id: String?,
    crispr_options: Map<String, String>?,
    gex_reference: Path?,
    gex_frna_probeset: Path?,
    gex_targetpanel: Path?,
    vdj_reference: Path?,
    vdj_primer_index: Path?,
    fb_reference: Path?,
    beam_antigen_panel: Path?,
    beam_control_panel: Path?,
    cmo_reference: Path?,
    cmo_barcodes: Path?,
    cmo_barcode_assignment: Path?,
    frna_sampleinfo: Path?,
    ocm_barcodes: Path?,
    vdj_t_fastq_id: String?,
    vdj_t_options: Map<String, String>?,
    vdj_t_gd_fastq_id: String?,
    vdj_t_gd_options: Map<String, String>?,
    vdj_b_fastq_id: String?,
    vdj_b_options: Map<String, String>?
) -> String {
    // Validate mutually exclusive barcode types
    if ([ocm_barcodes, cmo_barcodes, frna_sampleinfo].findAll { b -> b }.size() >= 2) {
        error("The ocm barcodes, cmo barcodes, and frna probes are mutually exclusive features. Please use only one per sample.")
    }

    // Determine which library types are present based on FASTQs and references
    def has_gex = gex_fastq_id && gex_reference
    def has_vdj = vdj_fastq_id && vdj_reference
    def has_ab = ab_fastq_id && fb_reference
    def has_beam = beam_fastq_id && beam_control_panel
    def has_cmo = cmo_fastq_id && cmo_barcodes
    def has_crispr = crispr_fastq_id && fb_reference
    def has_frna = gex_frna_probeset && frna_sampleinfo
    def has_ocm = ocm_barcodes

    def has_vdj_t = vdj_t_fastq_id && vdj_reference
    def has_vdj_t_gd = vdj_t_gd_fastq_id && vdj_reference
    def has_vdj_b = vdj_b_fastq_id && vdj_reference
    def has_any_vdj = has_vdj || has_vdj_t || has_vdj_t_gd || has_vdj_b

    if (has_vdj_t_gd && !vdj_primer_index) {
        error("VDJ-T-GD libraries require inner enrichment primers. Please provide them via the vdj_primer_index input.")
    }

    // Build [gene-expression] section
    // Cell Ranger requires the transcriptome reference for feature barcode libraries, even without GEX FASTQs
    def gex_section = []
    if (has_gex || (gex_reference && (has_ab || has_crispr || has_beam))) {
        gex_section += ['[gene-expression]']
        gex_section += ["reference,\$PWD/${gex_reference.name}"]

        // still allow frna probe-set for flex, but avoid adding when CMO or OCM barcodes or V(D)J libraries are present, since those are mutually exclusive with frna
        if (gex_frna_probeset && !has_cmo && !has_ocm && !has_any_vdj) {
            gex_section += ["probe-set,\$PWD/${gex_frna_probeset.name}"]
        }

        // GEX options forwarded from the gex_options input map
        gex_section += [
            'filter-probes',
            'r1-length',
            'r2-length',
            'chemistry',
            'expect-cells',
            'force-cells',
            'no-secondary',
            'check-library-compatibility',
            'no-target-umi-filter',
            'include-introns',
        ]
            .findAll { key -> gex_options?.containsKey(key) }
            .collect { key -> "${key},${gex_options[key]}" }
            .toList()

        // create-bam defaults to true if not specified
        gex_section += ["create-bam,${gex_options?.containsKey('create-bam') && gex_options['create-bam'] != null ? gex_options['create-bam'] : 'true'}"]

        if (gex_targetpanel) {
            gex_section += ["target-panel,\$PWD/${gex_targetpanel.name}"]
        }

        // CMO-related settings that live inside the [gene-expression] section
        if (has_cmo) {
            if (cmo_options?.containsKey('min-assignment-confidence')) {
                gex_section += ["min-assignment-confidence,${cmo_options['min-assignment-confidence']}"]
            }
            if (cmo_reference) {
                gex_section += ["cmo-set,\$PWD/${cmo_reference.name}"]
            }
            if (cmo_barcode_assignment) {
                gex_section += ["barcode-sample-assignment,\$PWD/${cmo_barcode_assignment.name}"]
            }
        }
    }

    // Build [feature] section
    def fb_section = []
    if (has_ab || has_crispr || has_beam) {
        fb_section += ['[feature]']
        if (has_ab || has_crispr) {
            fb_section += ['reference,\$PWD/fb_reference_copy.csv']
        }
        if (has_beam && beam_antigen_panel) {
            fb_section += ["reference,\$PWD/${beam_antigen_panel.name}"]
        }

        // r1/r2-length from ab_options takes priority over crispr_options
        def fb_opts: Map<String, String>? = null
        if (has_ab) {
            fb_opts = ab_options
        }
        else if (has_crispr) {
            fb_opts = crispr_options
        }
        if (fb_opts?.containsKey('r1-length')) {
            fb_section += ["r1-length,${fb_opts['r1-length']}"]
        }
        if (fb_opts?.containsKey('r2-length')) {
            fb_section += ["r2-length,${fb_opts['r2-length']}"]
        }
    }

    // Build [vdj] section
    def vdj_section = []
    if (has_any_vdj) {
        vdj_section += ['[vdj]']
        vdj_section += ["reference,\$PWD/${vdj_reference.name}"]
        if (vdj_primer_index) {
            vdj_section += ["inner-enrichment-primers,\$PWD/${vdj_primer_index.name}"]
        }

        // all VDJ libraries share one [vdj] section; the first present library's options are used
        def vdj_opts: Map<String, String>? = vdj_b_options
        if (has_vdj) {
            vdj_opts = vdj_options
        }
        else if (has_vdj_t) {
            vdj_opts = vdj_t_options
        }
        else if (has_vdj_t_gd) {
            vdj_opts = vdj_t_gd_options
        }
        if (vdj_opts?.containsKey('r1-length')) {
            vdj_section += ["r1-length,${vdj_opts['r1-length']}"]
        }
        if (vdj_opts?.containsKey('r2-length')) {
            vdj_section += ["r2-length,${vdj_opts['r2-length']}"]
        }
    }

    // Build [libraries] section
    def lib_section = ['[libraries]', 'fastq_id,fastqs,lanes,feature_types']
    if (has_gex) {
        lib_section += ["${gex_fastq_id},\$PWD/fastq_all/gex,,Gene Expression"]
    }
    if (has_vdj) {
        lib_section += ["${vdj_fastq_id},\$PWD/fastq_all/vdj,,VDJ"]
    }
    if (has_vdj_t) {
        lib_section += ["${vdj_t_fastq_id},\$PWD/fastq_all/vdj_t,,VDJ-T"]
    }
    if (has_vdj_t_gd) {
        lib_section += ["${vdj_t_gd_fastq_id},\$PWD/fastq_all/vdj_t_gd,,VDJ-T-GD"]
    }
    if (has_vdj_b) {
        lib_section += ["${vdj_b_fastq_id},\$PWD/fastq_all/vdj_b,,VDJ-B"]
    }
    if (has_ab) {
        lib_section += ["${ab_fastq_id},\$PWD/fastq_all/ab,,Antibody Capture"]
    }
    if (has_beam) {
        lib_section += ["${beam_fastq_id},\$PWD/fastq_all/beam,,Antigen Capture"]
    }
    if (has_crispr) {
        lib_section += ["${crispr_fastq_id},\$PWD/fastq_all/crispr,,CRISPR Guide Capture"]
    }
    if (has_cmo) {
        lib_section += ["${cmo_fastq_id},\$PWD/fastq_all/cmo,,Multiplexing Capture"]
    }

    // Build config content by combining all sections
    def config_lines = gex_section + fb_section + vdj_section + lib_section

    // Append sample sections if present
    if (has_cmo) {
        config_lines += ['[samples]', "\$(cat ${cmo_barcodes})"]
    }
    if (has_frna) {
        config_lines += ['[samples]', "\$(cat ${frna_sampleinfo})"]
    }
    if (has_ocm) {
        config_lines += ['[samples]', "\$(cat ${ocm_barcodes})"]
    }
    if (has_beam) {
        config_lines += ['[antigen-specificity]', "\$(cat ${beam_control_panel})"]
    }

    return config_lines.findAll { line -> line }.join('\n    ')
}
