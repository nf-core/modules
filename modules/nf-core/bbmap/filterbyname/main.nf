// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BBMAP_FILTERBYNAME {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        names_file: Path?,
        names_to_filter: String?,
        output_format: String,
        interleaved_output: Boolean,
        bbmap_filterbyname_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs reads, 'input/*'
    stageAs names_file, 'input/*'

    output:
    record(
        id: id,
        reads: files("${prefix}*.${output_format}"),
        log: file("${prefix}.log"),
    )

    script:
    def args = bbmap_filterbyname_args ?: ''
    prefix = output_prefix ?: id
    def input = single_end ? "in=\"${reads.join(' ')}\"" : "in=\"${reads[0]}\" in2=\"${reads[1]}\""
    def reads_out = (single_end || interleaved_output)
        ? ["${prefix}.${output_format}"]
        : ["${prefix}_1.${output_format}", "${prefix}_2.${output_format}"]
    def outputs = reads_out.size() == 1
        ? "out=\"${reads_out[0]}\""
        : "out1=\"${reads_out[0]}\" out2=\"${reads_out[1]}\""
    def names = [names_to_filter ?: '', names_file ? "${names_file}" : ''].findAll { name -> name }.join(',')
    def names_command = names ? "names=\"${names}\"" : ""

    def avail_mem = 3
    if (!task.memory) {
        log.info('[filterbyname] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = task.memory.toGiga()
    }

    // -da: BBMap 40.06 fails an assertion in WriterFactory.makeWriter for paired out1/out2 (bbushnell/BBTools#41)
    """
    filterbyname.sh \\
        -Xmx${avail_mem}g \\
        -da \\
        ${input} \\
        ${outputs} \\
        ${names_command} \\
        ${args} \\
        2>| >(tee "${prefix}.log" >&2)
    """

    stub:
    prefix = output_prefix ?: id
    def reads_out = (single_end || interleaved_output)
        ? ["${prefix}.${output_format}"]
        : ["${prefix}_1.${output_format}", "${prefix}_2.${output_format}"]
    def filtered = reads_out
        .collect { out_file ->
            output_format.endsWith('.gz')
                ? "echo '' | gzip > ${out_file}"
                : output_format.endsWith('.bz2')
                    ? "echo '' | bzip2 > ${out_file}"
                    : "touch ${out_file}"
        }
        .join('\n')

    """
    ${filtered}
    touch ${prefix}.log
    """
}
