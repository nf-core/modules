// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BRAKER3 {
    tag id
    label 'process_high'

    // Re. Conda from the BRAKER team:
    // Warning: installing GeneMark-ETP for BRAKER in conda environments has lead to multiple problems reported by users (Issues!).
    // We can not offer support for conda installations. Please use the singularity image instead.
    container "docker.io/teambraker/braker3:v3.0.7.5"

    input:
    record(
        id: String,
        fasta: Path,
        bam: Path?,
        rnaseq_sets_dirs: Path?,
        rnaseq_sets_ids: Path?,
        proteins: Path?,
        hintsfile: Path?,
        braker3_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gtf: file("${prefix}/braker.gtf"),
        cds: file("${prefix}/braker.codingseq"),
        aa: file("${prefix}/braker.aa"),
        log: file("${prefix}/braker.log"),
        hintsfile: file("${prefix}/hintsfile.gff", optional: true),
        gff3: file("${prefix}/braker.gff3", optional: true),
        citations: file("${prefix}/what-to-cite.txt")
    )

    script:
    def args        = braker3_args              ?: ''
    prefix          = output_prefix             ?: id
    def rna_ids     = rnaseq_sets_ids           ? "--rnaseq_sets_ids=${rnaseq_sets_ids}"      : ''
    def rna_dirs    = rnaseq_sets_dirs          ? "--rnaseq_sets_dirs=${rnaseq_sets_dirs}"    : ''
    def bam_arg     = bam                       ? "--bam=${bam}"                              : ''
    def prot_arg    = proteins                  ? "--prot_seq=${proteins}"                    : ''
    def hints       = hintsfile                 ? "--hints=${hintsfile}"                      : ''
    def new_species = args.contains('--species')? ''                                          : '--species new_species'
    """
    cp -r \$AUGUSTUS_CONFIG_PATH \\
        augustus_config

    chmod -R a+w \\
        augustus_config

    perl -p -e 's/^(>\\S+).*\$/\$1/' \\
        ${fasta} \\
        > ${prefix}.name.only.genome.masked.fasta

    braker.pl \\
        --genome ${prefix}.name.only.genome.masked.fasta \\
        ${new_species} \\
        --workingdir ${prefix} \\
        --AUGUSTUS_CONFIG_PATH "\$(pwd)/augustus_config" \\
        --threads ${task.cpus} \\
        ${rna_ids} \\
        ${rna_dirs} \\
        ${bam_arg} \\
        ${prot_arg} \\
        ${hints} \\
        ${args}
    """

    stub:
    def args        = braker3_args                          ?: ''
    prefix          = output_prefix                         ?: id
    def rna_ids     = rnaseq_sets_ids                       ? "--rnaseq_sets_ids=${rnaseq_sets_ids}"      : ''
    def hints       = hintsfile                             ? "--hints=${hintsfile}"                      : ''
    def touch_hints = (rna_ids || bam || proteins || hints) ? "touch ${prefix}/hintsfile.gff"             : ''
    def touch_gff   = args.contains('--gff3')               ? "touch ${prefix}/braker.gff3"               : ''
    """
    mkdir "${prefix}"

    touch "${prefix}/braker.gtf"
    touch "${prefix}/braker.codingseq"
    touch "${prefix}/braker.aa"
    ${touch_hints}
    touch "${prefix}/braker.log"
    touch "${prefix}/what-to-cite.txt"
    ${touch_gff}
    """
}
