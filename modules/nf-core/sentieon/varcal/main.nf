// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_VARCAL {
    tag id
    label 'process_low'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        resource_vcf: List<Path>,
        resource_tbi: List<Path>,
        fasta: Path,
        fai: Path,
        labels: List<String>?,
        sentieon_varcal_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        recal: file("*.recal"),
        idx: file("*.idx"),
        tranches: file("*.tranches"),
        plots: file("*plots.R", optional: true),
    )

    script:
    def args = sentieon_varcal_args ?: ''
    def prefix = output_prefix ?: id

    // Process labels to create the command string
    // labels is a list. Here is an example of what labels might look like:
    // ['--resource:dbsnp,known=false,training=true,truth=false,prior=2.0 dbsnp_146.hg38.vcf.gz', '--resource:gatk,known=false,training=true,truth=true,prior=10.0 Homo_sapiens_assembly38.known_indels.vcf.gz --resource:mills,known=false,training=true,truth=true,prior=10.0 Mills_and_1000G_gold_standard.indels.hg38.vcf.gz']
    def labels_command = ''
    def labels_input = labels
    if (labels_input != null) {
        // Each list element may itself contain multiple `--resource:` directives
        // (e.g. when params.known_indels_vqsr packs both `gatk` and `mills` into
        // one string), so split each element on `--resource:` just like the
        // String branch does, then process each individual resource.
        def processedResources = labels_input.collectMany { label ->
            (label =~ /(?:--resource:|^)((?:(?!--resource:)[\s\S])*)/)
                .findAll()
                .collect { m -> m[1] }
                .findAll()
                .collect { resource_string ->
                    def space = resource_string.indexOf(' ')
                    if (space < 0) {
                        error("Expected the resource string '${resource_string}' to contain two elements separated by a space.")
                    }
                    def items = [resource_string.substring(0, space), resource_string.substring(space + 1)]
                    "--resource ${items[1]} --resource_param ${items[0].replaceFirst('^--resource:', '')}"
                }
        }
        labels_command = processedResources.join(' ')
    }

    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""
    """
    ${sentieonLicense}

    sentieon driver \\
        -r ${fasta} \\
        --algo VarCal \\
        -v ${vcf} \\
        --tranches_file ${prefix}.tranches \\
        ${labels_command} \\
        ${args} \\
        ${prefix}.recal
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.recal
    touch ${prefix}.idx
    touch ${prefix}.tranches
    touch ${prefix}plots.R
    """
}
