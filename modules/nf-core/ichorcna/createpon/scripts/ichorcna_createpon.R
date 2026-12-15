#!/usr/bin/env Rscript
# Usage: ichorcna_createpon.R WIGS PREFIX GC_WIG MAP_WIG CENTROMERE REP_TIME_WIG EXONS ARGS
# WIGS is space-separated. Optional files are '' when absent. ARGS is extra createPanelOfNormals arguments as R code.
cli <- commandArgs(trailingOnly = TRUE)
wigs         <- cli[1]
prefix       <- cli[2]
gc_wig       <- cli[3]
map_wig      <- cli[4]
centromere   <- cli[5]
rep_time_wig <- cli[6]
exons        <- cli[7]
args         <- cli[8]

map       <- if (nzchar(map_wig))      paste0("mapWig='", map_wig, "',")          else 'mapWig=NULL,'
centro    <- if (nzchar(centromere))   paste0("centromere='", centromere, "',")   else ''
rep       <- if (nzchar(rep_time_wig)) paste0("repTimeWig='", rep_time_wig, "',") else 'repTimeWig=NULL,'
exons_opt <- if (nzchar(exons))        paste0("exons.bed='", exons, "',")         else ''

library("ichorCNA")
library("yaml")
library("GenomeInfoDb")

options(UCSC.goldenPath.url = "https://hgdownload2.soe.ucsc.edu/goldenPath")

write.table(strsplit(wigs," ")[[1]],"filelist.txt", row.names = FALSE, col.names = FALSE)

call_text <- paste0(
    "createPanelOfNormals(\n",
    "    gcWig='", gc_wig, "',\n",
    "    ", map, "\n",
    "    ", rep, "\n",
    "    filelist = \"filelist.txt\",\n",
    "    outfile = \"", prefix, "\",\n",
    "    ", exons_opt, "\n",
    "    ", centro, "\n",
    "    ", args, "\n",
    ")"
)
eval(parse(text = call_text))
