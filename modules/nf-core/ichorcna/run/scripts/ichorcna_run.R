#!/usr/bin/env Rscript
# Usage: ichorcna_run.R WIG PREFIX CPUS GC_WIG NORMAL_WIG NORMAL_PANEL MAP_WIG CENTROMERE REP_TIME_WIG EXONS ARGS
# Optional files are '' when absent. ARGS is extra run_ichorCNA arguments as R code, each followed by a comma.
cli <- commandArgs(trailingOnly = TRUE)
wig          <- cli[1]
prefix       <- cli[2]
cpus         <- cli[3]
gc_wig       <- cli[4]
normal_wig   <- cli[5]
normal_panel <- cli[6]
map_wig      <- cli[7]
centromere   <- cli[8]
rep_time_wig <- cli[9]
exons        <- cli[10]
args         <- cli[11]

norm   <- if (nzchar(normal_wig))   paste0("normal_wig='", normal_wig, "',")     else 'normal_wig=NULL,'
pon    <- if (nzchar(normal_panel)) paste0("normal_panel='", normal_panel, "',") else 'normal_panel=NULL,'
map    <- if (nzchar(map_wig))      paste0("mapWig='", map_wig, "',")           else 'mapWig=NULL,'
centro <- if (nzchar(centromere))   paste0("centromere='", centromere, "',")    else ''
rep    <- if (nzchar(rep_time_wig)) paste0("repTimeWig='", rep_time_wig, "',")  else 'repTimeWig=NULL,'
exon   <- if (nzchar(exons))        paste0("exons.bed='", exons, "',")          else ''

library("ichorCNA")
library("yaml")
library("GenomeInfoDb")

options(UCSC.goldenPath.url = "https://hgdownload2.soe.ucsc.edu/goldenPath")

call_text <- paste0(
    "run_ichorCNA(\n",
    "    tumor_wig='", wig, "',\n",
    "    id='", prefix, "',\n",
    "    cores=", cpus, ",\n",
    "    gcWig='", gc_wig, "',\n",
    "    ", norm, "\n",
    "    ", pon, "\n",
    "    ", map, "\n",
    "    ", centro, "\n",
    "    ", rep, "\n",
    "    ", exon, "\n",
    "    ", args, "\n",
    "    outDir=\".\"\n",
    ")"
)
eval(parse(text = call_text))
