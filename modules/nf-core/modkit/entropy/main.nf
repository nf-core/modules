nextflow.enable.types = true

process MODKIT_ENTROPY {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: List<Path>,
        bais: List<Path>,
        fasta: Path,
        fai: Path,
        regions: Path?,
        modkit_entropy_args: String?,
        output_prefix: String?
    )

    stage:
    // stageAs '?/*' prevents filename collisions when multiple BAMs from the
    // same sample (e.g. technical replicates) are passed to a single run.
    stageAs bams, 'in/?/*'
    stageAs bais, 'in/?/*'

    output:
    record(
        id: id,
        bed: file("*.bed", optional: true),
        regions_bed: file("entropy_regions/*.bed", optional: true),
        bedgraph: file("entropy_regions/*.bedgraph", optional: true),
        log: file("*.log", optional: true),
    )

    script:
    def args = modkit_entropy_args ?: ''
    def prefix = output_prefix ?: id
    def bam_args = bams.collect { bam -> "--in-bam ${bam}" }.join(' ')
    // modkit entropy's --out-bed expects a FILE without --regions, and a DIRECTORY with --regions
    def out_arg = regions ? "--regions ${regions} --out-bed entropy_regions --prefix ${prefix}" : "--out-bed ${prefix}.bed"
    def mkdir = regions ? "mkdir -p entropy_regions" : ""
    """
    ${mkdir}

    modkit \\
        entropy \\
        ${args} \\
        --threads ${task.cpus} \\
        --ref ${fasta} \\
        ${out_arg} \\
        ${bam_args}
    """

    stub:
    def prefix = output_prefix ?: id
    // With --regions, modkit writes a directory containing <prefix>_regions.bed
    // and <prefix>_windows.bedgraph instead of the single BED written otherwise.
    if (regions) {
        """
        mkdir -p entropy_regions
        touch entropy_regions/${prefix}_regions.bed
        touch entropy_regions/${prefix}_windows.bedgraph
        """
    }
    else {
        """
        touch ${prefix}.bed
        """
    }
}
