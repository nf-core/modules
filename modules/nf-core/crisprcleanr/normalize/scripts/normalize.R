#!/usr/bin/env Rscript
# Usage: normalize.R COUNT_FILE LIBRARY_FILE MIN_READS ID MIN_TARGETED_GENES PREFIX
cli <- commandArgs(trailingOnly = TRUE)
count_file         <- cli[1]
library_file       <- cli[2]
min_reads          <- eval(parse(text = cli[3]))
exp_id             <- cli[4]
min_targeted_genes <- eval(parse(text = cli[5]))
prefix             <- cli[6]

library(CRISPRcleanR)
library <- read.delim(library_file, header=T,sep="\t")
row.names(library) <- library[["CODE"]]
normANDfcs <- ccr.NormfoldChanges(count_file,saveToFig = FALSE,min_reads=min_reads,EXPname=exp_id, libraryAnnotation=library,display=FALSE)
gwSortedFCs <- ccr.logFCs2chromPos(normANDfcs[["logFCs"]],library)
correctedFCs <- ccr.GWclean(gwSortedFCs,display=FALSE,label=exp_id)
correctedCounts <- ccr.correctCounts(exp_id,
                        normANDfcs[["norm_counts"]],
                        correctedFCs,
                        library,
                        minTargetedGenes=min_targeted_genes,
                        OutDir='./')

write.table(correctedCounts, file=paste0(prefix,"_norm_table.tsv"),row.names=FALSE,quote=FALSE,sep="\t")
