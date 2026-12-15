// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HTSLIB_BGZIPTABIX {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        infile: Path,
        infile_tbi: Path?,
        regions: Path?,
        action: String,
        make_index: Boolean,
        out_ext: String?,
        htslib_bgziptabix_args: String?,
        tabix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file(outfile),
        index: file("${outfile}.{tbi,csi}", optional: true),
        gzi: file("${outfile}.gzi", optional: true),
    )

    script:
    def allowed_actions = ["compress", "decompress"]
    if (action !in allowed_actions) {
        error("htslib/bgziptabix: Invalid action: ${action}. Allowed actions are: ${allowed_actions.join(', ')}")
    }

    if (action == "decompress" && make_index) {
        log.warn("htslib/bgziptabix: Cannot create index when decompressing. Ignoring make_index option.")
    }

    // bgzip -c -i names the .gzi after the input and a BGZF input is only linked, so the .gzi is built afterwards with bgzip -r
    def args_list = (htslib_bgziptabix_args ?: '').tokenize()
    def gzi_requested = args_list.any { arg -> arg in ['-i', '--index'] }
    if (action == "decompress" && gzi_requested) {
        log.warn("htslib/bgziptabix: Cannot create a .gzi index when decompressing. Ignoring -i/--index in ext.args.")
    }
    def make_gzi = action == "compress" && gzi_requested
    def args = args_list.findAll { arg -> arg !in ['-i', '--index'] }.join(' ')
    def args2 = tabix_args ?: ''
    def prefix = output_prefix ?: id
    outfile = action == "compress" ? (out_ext ? "${prefix}.${out_ext}.gz" : "${prefix}.gz") : (out_ext ? "${prefix}.${out_ext}" : prefix)

    def compress_cmd = action == "compress" ? "bgzip -c ${args} -@ ${task.cpus}" : "cat"
    def bgzip_cmd = action == "compress" ? "if [ '\$(basename ${infile})' != '\$(basename ${outfile})' ]; then ln -s ${infile} ${outfile}; fi" : "bgzip -c -d ${args} -@ ${task.cpus} ${infile} > ${outfile}"

    def regions_arg = regions ? "-R ${regions}" : ""
    def tabix_cmd = (make_index && !infile_tbi) ? "tabix -@ ${task.cpus} ${regions_arg} ${args2} -f ${outfile}" : ""
    def link_tabix_cmd = make_index && infile_tbi ? "ln -s ${infile_tbi} ${outfile}.${infile_tbi.extension}" : ""
    def uncompressed_cmd = action == "compress" ? "${compress_cmd} ${infile} > ${outfile}" : (infile.getName() == outfile ? "" : "ln -s ${infile} ${outfile}")
    def gzi_cmd = make_gzi ? "bgzip -r -@ ${task.cpus} ${outfile}" : ""
    """
    ${link_tabix_cmd}

    FILE_TYPE=\$(htsfile ${infile})

    case "\$FILE_TYPE" in
        *BGZF-compressed*)
            ${bgzip_cmd} ;;
        *gzip-compressed*)
            [ "\$(basename ${infile})" == "\$(basename ${outfile})" ] && echo "Input and output names cannot be the same" && exit 1
            bgzip -d -c -@ ${task.cpus} ${infile} | ${compress_cmd} > ${outfile} ;;
        *bzip2-compressed*)
            bzcat ${infile} | ${compress_cmd} > ${outfile} ;;
        *XZ-compressed*)
            xzcat ${infile} | ${compress_cmd} > ${outfile} ;;
        *)
            ${uncompressed_cmd} ;;
    esac

    ${gzi_cmd}
    ${tabix_cmd}
    """

    stub:
    def args_list = (htslib_bgziptabix_args ?: '').tokenize()
    def gzi_requested = args_list.any { arg -> arg in ['-i', '--index'] }
    if (action == "decompress" && gzi_requested) {
        log.warn("htslib/bgziptabix: Cannot create a .gzi index when decompressing. Ignoring -i/--index in ext.args.")
    }
    def make_gzi = action == "compress" && gzi_requested
    def args = args_list.findAll { arg -> arg !in ['-i', '--index'] }.join(' ')
    def args2 = tabix_args ?: ''
    def prefix = output_prefix ?: id
    outfile = action == "compress" ? (out_ext ? "${prefix}.${out_ext}.gz" : "${prefix}.gz") : (out_ext ? "${prefix}.${out_ext}" : prefix)

    def touch_cmd = action == "compress" ? "echo | bgzip -c" : "echo"
    def index_fmt = args2.contains('-C') ? 'csi' : 'tbi'
    def tabix_cmd = make_index ? "touch ${outfile}.${index_fmt}" : ""
    def link_tabix_cmd = make_index && infile_tbi ? "ln -s ${infile_tbi} ${outfile}.${infile_tbi.extension}" : ""
    def gzi_cmd = make_gzi ? "touch ${outfile}.gzi" : ""
    """
    echo ${args}

    ${touch_cmd} > ${outfile}

    ${gzi_cmd}
    ${tabix_cmd}
    ${link_tabix_cmd}
    """
}
