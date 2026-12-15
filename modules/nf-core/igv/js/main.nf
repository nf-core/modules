// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process IGV_JS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        index: Path,
        igv_js_args: String?,
        igv_js_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        browser: file("*_genome-browser.html"),
        align_files: file(alignment.name),
        index_files: file(index.name)
    )

    script:
    def browser_args = igv_js_args ?: ''
    def track_args = igv_js_args2 ?: ''
    def prefix = output_prefix ?: id
    """
    cat  <<IGV > ${prefix}_genome-browser.html
    <html>
        <head>
            <script src="https://cdn.jsdelivr.net/npm/igv@2.13.9/dist/igv.min.js"></script> <!-- https://github.com/igvteam/igv.js/ -->
        </head>
        <body>

        <div id="igv-div"></div>
        <script>
            var igvDiv = document.getElementById("igv-div");
            var options =
            {
                ${browser_args},
                tracks: [
                    {
                        "name": "${prefix}",
                        "url": "${alignment}",
                        "indexURL": "${index}",
                        ${track_args}
                    }
                ]
            };
            igv.removeAllBrowsers();
            igv.createBrowser(igvDiv, options)
                .then(function(browser){
                    igv.browser = browser;
                })
        </script>

        </body>
    </html>
    IGV
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_genome-browser.html
    """
}
