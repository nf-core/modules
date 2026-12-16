// TODO nf-core: If in doubt look at other nf-core/modules to see how we are doing things! :)
//               https://github.com/nf-core/modules/tree/master/modules/nf-core/
//               You can also ask for help via your pull request or on the #modules channel on the nf-core Slack workspace:
//               https://nf-co.re/join
// TODO nf-core: A module file SHOULD only define input and output files as command-line parameters.
//               All other parameters MUST be provided using the "task.ext" directive, see here:
//               https://www.nextflow.io/docs/latest/process.html#ext
//               where "task.ext" is a string.
//               Any parameters that need to be evaluated in the context of a particular sample
//               e.g. single-end/paired-end data MUST also be defined and evaluated appropriately.
// TODO nf-core: Software that can be piped together SHOULD be added to separate module files
//               unless there is a run-time, storage advantage in implementing in this way
//               e.g. it's ok to have a single module for bwa to output BAM instead of SAM:
//                 bwa mem | samtools view -B -T ref.fasta
// TODO nf-core: Optional inputs are not currently supported by Nextflow. However, using an empty
//               list (`[]`) instead of a file can be used to work around this issue.

process SMARTPCA {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/07/073a87532f88845132a575101cfb4d0025786ac1f3fb56314938a2523d0d0af8/data':
        'community.wave.seqera.io/library/eigensoft:9.0.0--1ff6eea74cf655bf' }"

    input:
    tuple val(meta), path(geno), path(snp), path(ind)
    tuple val(meta2), path(poplist)
    tuple val(meta3), path(badsnpname)
    tuple val(meta4), path(elllistname)
    tuple val(meta5), path(xregionname)

    output:
    tuple val(meta), path("*.evec"), emit: evec
    tuple val(meta), path("*.eval"), emit: eval
    tuple val(meta), path("*.log"), emit: log
    tuple val(meta), path("*.txt"), emit: ellout, optional:true
    tuple val(meta), path("*.weight"), emit: snpweightoutname, optional:true
    tuple val(meta), path("*.outlier"), emit: outlieroutname, optional:true
    tuple val(meta), path("*.deletesnpoutname"), emit: deletesnpoutname, optional:true
    tuple val("${task.process}"), val('smartpca'), eval("smartpca -v 2>&1 | grep -m1 '## smartpca version' | cut -f4 -d ' '"), topic: versions, emit: versions_smartpca
    


    when:
    task.ext.when == null || task.ext.when

    script:

    //input
    def par_elllistname       = ellistname         ?  "elllistname = ${ellistname}" : ''
    def par_xregionname       = xregionname      ? "xregionname = ${xregionname}" : ''
    def par_poplistname       = poplistname    ? "poplistname = ${poplistname}" : ''
    def par_badsnpname       = badsnpname     ? "badsnpname = ${"badsnpname"}" : ''

    // validation
   // (task.ext.args?.getAt("lopos") | task.ext.args?.getAt("hipos")) & !task.ext.args?.getAt("chrom") ? "warning : pass"
    //task.ext.args?.getAt("par_elllistname") & task.ext.args?.getAt("numoutlierevec") != 2 ? warning : pass
   // (task.ext.args?.getAt("par_ellout") | task.ext.args?.getAt("ellconf")) & !task.ext.args?.getAt("ellistname") ? warning : pass
    

    //process
    def numoutevec       = task.ext.args?.getAt("numoutevec")         ? "numoutevec = ${task.ext.args["numoutevec"]}" : "numoutevec = 10" 
    def numoutlieriter       = task.ext.args?.getAt("numoutlieriter")         ? "numoutlieriter = ${task.ext.args["numoutlieriter"]}" : "numoutlieriter = 5" 
    def numoutlierevec       = task.ext.args?.getAt("numoutlierevec")         ? "numoutlierevec = ${task.ext.args["numoutlierevec"]}" : "numoutlierevec = 10" 
    def outliersigmathresh       = task.ext.args?.getAt("outliersigmathresh")         ? "outliersigmathresh = ${task.ext.args["outliersigmathresh"]}" : "outliersigmathresh = 10" 
    def chrom       = task.ext.args?.getAt("chrom")         ? " chrom = ${task.ext.args[" chrom"]}" : " chrom = TRUE"
    def lopos       = task.ext.args?.getAt("lopos")         ? "lopos = ${task.ext.args["lopos"]}" : "lopos = TRUE"
    def hipos       = task.ext.args?.getAt("hipos")         ? "hipos = ${task.ext.args["hipos"]}" : "hipos = TRUE"
    def hiprecision       = task.ext.args?.getAt("hiprecision")         ? "hiprecision = ${task.ext.args["hiprecision"]}" : "hiprecision = NO"
    def inbreed       = task.ext.args?.getAt("inbreed")         ? "inbreed = ${task.ext.args["inbreed"]}" : "inbreed = NO"
    def hashcheck       = task.ext.args?.getAt("hashcheck")         ? "hashcheck = ${task.ext.args["hashcheck"]}" : "hashcheck = YES"
    def numchrom       = task.ext.args?.getAt("numchrom")         ? "numchrom = ${task.ext.args["numchrom"]}" : "numchrom = 22"
    def outliermode       = task.ext.args?.getAt("outliermode")         ? "outliermode ${task.ext.args["outliermode"]}" : "outliermode = 0"
    def lsqproject       = task.ext.args?.getAt("lsqproject")         ? "lsqproject = ${task.ext.args["lsqproject"]}" : "lsqproject = YES"
    def numthreads       = task.ext.args?.getAt("numthreads")         ? "numthreads = ${task.ext.args["numthreads"]}" : "numthreads = 1"
    def shrinkmode       = task.ext.args?.getAt("shrinkmode")         ? "shrinkmode = ${task.ext.args["shrinkmode"]}" : "shrinkmode = NO"
    def newshrink       = task.ext.args?.getAt("newshrink")         ? "newshrink = ${task.ext.args["newshrink"]}" : "newshrink = NO"
    def ellconf       = task.ext.args?.getAt("ellconf")         ? "ellconf = ${task.ext.args["ellconf"]}" : "ellconf = 0.95"
    def autoshrink       = task.ext.args?.getAt("autoshrink")         ? "autoshrink = ${task.ext.args["autoshrink"]}" : "autoshrink = NO"


    // output 
    def par_ellout       = task.ext.args?.getAt("ellout")         ? "ellout = ${task.ext.args["ellout"]}" : "ellout = TRUE" 
    def par_snpweightoutname     = task.ext.args?.getAt("snpweightoutname")         ? "snpweightoutname = ${task.ext.args["snpweightoutname"]}" : "snpweightoutname = TRUE" 
    def par_outlieroutname      = task.ext.args?.getAt("outlieroutname")         ? "outlieroutname = ${task.ext.args["outlieroutname"]}" : '' 
    def par_deletesnpoutname       = task.ext.args?.getAt("deletesnpoutname")         ? "deletesnpoutname ${task.ext.args["deletesnpoutname"]}" : "deletesnpoutname = TRUE"
    
    
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    cat <<EOF > ${prefix}.par
    genotypename: ${geno}
    snpname: ${snp}
    indivname: ${ind}
    evecoutname: ${prefix}.evec
    evaloutname: ${prefix}.eval
    ${par_elllistname}
    ${par_xregionname}
    ${par_poplistname}
    ${par_badsnpname}
    ${numoutevec}
    ${numoutlieriter}
    ${numoutlierevec}
    ${outliersigmathresh}
    ${chrom}
    ${lopos}
    ${hipos}
    ${hiprecision}
    ${inbreed}
    ${hashcheck}
    ${numchrom}
    ${outliermode}
    ${lsqproject}
    ${numthreads}
    ${shrinkmode}
    ${newshrink}
    ${ellconf}
    ${autoshrink}
    ${par_ellout}
    ${par_snpweightoutname}
    ${par_outlieroutname}
    ${par_deletesnpoutname}
    
    EOF

    smartpca \\
        -p ${prefix}.par > ${log}.log
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo $args
    
    touch ${prefix}.par
    touch ${prefix}.eval 
    touch ${prefix}.evec
    touch ${prefix}.log
    """
}
