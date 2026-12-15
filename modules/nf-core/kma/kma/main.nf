// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KMA_KMA {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        index: Path,
        interleaved: Boolean,
        kma_kma_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        res: file("*.res", optional: true),
        fsa: file("*.fsa", optional: true),
        aln: file("*.aln", optional: true),
        frag: file("*.frag.gz", optional: true),
        matrix: file("*.mat.gz", optional: true),
        vcf: file("*.vcf.gz", optional: true),
        sam: file("*.sam", optional: true),
        spa: file("*.spa", optional: true)
    )

    script:
    def args = kma_kma_args ?: ''
    def prefix = output_prefix ?: id

    // Handle different read formats
    def read_command = interleaved ? "-int ${reads.join(' ')}" : single_end ? "-i ${reads.join(' ')}" : "-ipe ${reads.join(' ')}"
    def sam_output = args.contains("-sam") ? "> ${prefix}.sam" : ''
    """
    # Determine index base name by looking for required index files
    INDEX_BASE=""
    INDEX_FILES=\$(ls ${index}/*.seq.b 2>/dev/null || ls ${index}/*/*.seq.b 2>/dev/null || echo "")

    if [ -n "\$INDEX_FILES" ]; then
        # Extract the base name from the first matching index file
        INDEX_FILE=\$(echo "\$INDEX_FILES" | head -n 1)
        INDEX_BASE=\${INDEX_FILE%.seq.b}
        echo "Using index base: \$INDEX_BASE"
    else
        # If no *.seq.b files found, try to check if the index itself is the base name
        if [ -f "${index}.seq.b" ]; then
            INDEX_BASE="${index}"
            echo "Using index base: \$INDEX_BASE"
        else
            echo "Error: Could not find proper KMA index files" >&2
            exit 1
        fi
    fi

    # FIXME: https://github.com/nf-core/modules/pull/7251
    # Run kma and handle exit code 95 as success
    kma \\
        ${read_command} \\
        -o ${prefix} \\
        -t_db \$INDEX_BASE \\
        ${args} \\
        ${sam_output} || [ \$? -eq 95 ]

    """

    stub:
    def args = kma_kma_args ?: ''
    def prefix = output_prefix ?: id
    def create_alignments = args.contains('-Sparse') ?
        "touch ${prefix}.spa" :
        "touch ${prefix}.res; touch ${prefix}.fsa; touch ${prefix}.aln; echo \"\" | gzip > ${prefix}.frag.gz"
    def create_mat = args.contains('-mat') ? "echo \"\" | gzip > ${prefix}.mat.gz" : ""
    def create_vcf = args.contains('-vcf') ? "echo \"\" | gzip > ${prefix}.vcf.gz" : ""
    def create_sam = args.contains('-sam') ? "touch ${prefix}.sam" : ""
    """
    ${create_alignments}
    ${create_mat}
    ${create_vcf}
    ${create_sam}
    """
}
