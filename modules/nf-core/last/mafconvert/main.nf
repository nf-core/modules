// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LAST_MAFCONVERT {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        maf: Path,
        fasta: Path?,
        fai: Path?,
        gzi: Path?,
        sizes: Path?,
        dict: Path?,
        format: String,
        last_mafconvert_args: String?,
        samtools_sort_args: String?,
        bcftools_mpileup_args: String?,
        bcftools_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        alignment: file("*.{axt.gz,bam,bcf,bed.gz,blast.gz,blasttab.gz,blasttabplus.gz,chain.gz,cram,gff.gz,html.gz,psl.gz,sam.gz,tab.gz}"),
        index: file("*.{bai,crai,csi}", optional: true),
        stats: file("*.stats", optional: true),
    )

    script:
    def args = last_mafconvert_args ?: '' // maf-convert
    def args2 = samtools_sort_args ?: '' // samtools sort
    def args3 = bcftools_mpileup_args ?: '' // bcftools mpileup
    def args4 = bcftools_call_args ?: '' // bcftools call
    def prefix = output_prefix ?: id
    if (format == 'bcf') {
        // --write-index can not be used when samtools sort outputs to stdout like in the bcf case.
        args2 = args2?.replaceAll(/\s*--write-index\b/, '')
    }
    """
    set -o pipefail

    if [ -f "${dict?.name ?: ''}" ]; then
        DICT_ARGS="-f ${dict?.name ?: ''}"
        if [ "${format}" = "cram" ]; then
            REF_CRAM=\$(grep '^@SQ' ${dict?.name ?: ''} | sed -n 's/.*UR:\\([^ \\t]*\\).*/\\1/p' | uniq)
            if [ -r \$REF_CRAM ]; then
                REF_ARGS=''
            else
                REF_ARGS="--reference ${fasta?.name ?: ''}"
            fi
        fi
    else
        DICT_ARGS="-d"
    fi

    case ${format} in
        gff)
            {
                echo "##gff-version 3"
                [ -f "${sizes?.name ?: ''}" ] && awk '{ printf "##sequence-region %s 1 %s\\n", \$1, \$2 }' ${sizes?.name ?: ''}
                maf-convert ${args} -n gff ${maf}
            } | gzip --no-name > ${prefix}.gff.gz
            ;;
        sam)
            maf-convert ${args} \$DICT_ARGS sam ${maf} -r 'ID:${id} SM:${id}' |
                samtools sort -O sam |
                gzip --no-name > ${prefix}.sam.gz
            ;;
        bam)
            maf-convert ${args} \$DICT_ARGS sam ${maf} -r 'ID:${id} SM:${id}' |
                samtools sort ${args2} -O bam  -o ${prefix}.bam
            ;;
        cram)
            # Note 1: CRAM output is not supported if the genome is compressed with something else than bgzip.
            maf-convert ${args} \$DICT_ARGS sam ${maf} -r 'ID:${id} SM:${id}' |
                samtools sort ${args2} -O cram \$REF_ARGS -o ${prefix}.cram
            ;;
        bcf)
            maf-convert ${args} \$DICT_ARGS sam ${maf} -r 'ID:${id} SM:${id}' |
                samtools sort ${args2} -u | bcftools mpileup ${args3} --fasta-ref ${fasta?.name ?: ''} -Ou - | bcftools call ${args4} -Ob -o ${prefix}.bcf
            bcftools stats ${prefix}.bcf > ${prefix}.stats
            ;;
        blasttab+)
            maf-convert ${args} ${format} ${maf} |
                gzip --no-name > ${prefix}.blasttabplus.gz
            ;;
        *)
            maf-convert ${args} ${format} ${maf} |
                gzip --no-name > ${prefix}.${format}.gz
            ;;
    esac
    """

    stub:
    def prefix = output_prefix ?: id
    """
    case ${format} in
        bam)
            touch ${prefix}.${format}
            ;;
        cram)
            touch ${prefix}.${format}
            ;;
        *)
            echo "" | gzip > ${prefix}.${format}.gz
            ;;
    esac
    """
}
