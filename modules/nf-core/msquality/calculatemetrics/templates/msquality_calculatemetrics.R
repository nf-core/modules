#!/usr/bin/env Rscript

input <- ${groovy.json.JsonOutput.toJson(mzml.name)}
prefix <- ${groovy.json.JsonOutput.toJson((task.ext.prefix ?: meta.id).toString())}
label <- ${groovy.json.JsonOutput.toJson(meta.id.toString())}
raw_args <- ${groovy.json.JsonOutput.toJson((task.ext.args ?: '').toString())}
if (!endsWith(tolower(input), ".mzml")) stop("Expected an uncompressed mzML input: ", input)
if (!nzchar(prefix) || basename(prefix) != prefix) stop("The output prefix must be a file name.")

SUPPORTED_METRICS <- c(
    "numberSpectra",
    "chromatographyDuration",
    "rtAcquisitionRange",
    "mzAcquisitionRange",
    "numberEmptyScans",
    "areaUnderTic",
    "areaUnderTicRtQuantiles",
    "ticQuantileRtFraction",
    "ticQuartileToQuartileLogRatio",
    "msSignal10xChange"
)

parse_selected_metrics <- function(args_str) {
  trimmed <- trimws(args_str)
  if(!nzchar(trimmed)) return(SUPPORTED_METRICS)
  tokens <- scan(text = trimmed, what = character(), quiet = TRUE)
  if (length(tokens) == 2L && tokens[[1L]] == "--metrics") {
      selected <- tokens[[2L]]
  } else if (length(tokens) == 1L && startsWith(tokens[[1L]], "--metrics=")) {
      selected <- substring(tokens[[1L]], nchar("--metrics=") + 1L)
  } else {
      stop("Unsupported ext.args (expected '--metrics a,b,c'): ", args_str)
  }
  metrics <- trimws(unlist(strsplit(selected, ",", fixed = TRUE)))
  metrics <- metrics[nzchar(metrics)]
  unknown <- setdiff(metrics, SUPPORTED_METRICS)
  if (!length(metrics) || length(unknown)) {
      stop(
          "Unsupported metric(s): ", paste(unknown, collapse = ", "),
          ". Supported: ", paste(SUPPORTED_METRICS, collapse = ", ")
      )
  }
  unique(metrics)
}

selected_metrics <- parse_selected_metrics(raw_args)
want <- function(name) name %in% selected_metrics

suppressPackageStartupMessages({
    library(MsQuality)
    library(Spectra)
    library(rmzqc)
})

BiocParallel::register(BiocParallel::SerialParam())
spectra <- Spectra(input, source = MsBackendMzR())
if (!length(spectra)) stop("Input contains no spectra: ", input)

ms1 <- filterMsLevel(spectra, 1L)
ms2 <- filterMsLevel(spectra, 2L)
values <- list()
# Duplicate numberSpectra names so attr(result, method) resolves each PSI-MS accession
if (want("numberSpectra")) {
    values <- c(values, list(
        numberSpectra = numberSpectra(spectra, msLevel = 1L),
        numberSpectra = numberSpectra(spectra, msLevel = 2L)
    ))
}
if (any(is.finite(rtime(spectra)))) {
    timed <- spectra[is.finite(rtime(spectra))]
    if (want("chromatographyDuration")) {
        values[["chromatographyDuration"]] <- chromatographyDuration(timed)
    }
    if (want("rtAcquisitionRange")) {
        values[["rtAcquisitionRange"]] <- rtAcquisitionRange(timed, msLevel = unique(msLevel(timed)))
    }
}
# MsQuality::mzAcquisitionRange inspects only MS2.
if (want("mzAcquisitionRange") && length(ms2)) {
    precursors <- ms2[is.finite(precursorMz(ms2))]
    if (length(precursors)) values[["mzAcquisitionRange"]] <- mzAcquisitionRange(precursors)
}
if (length(ms1)) {
    if (want("numberEmptyScans")) {
        values[["numberEmptyScans"]] <- numberEmptyScans(ms1)
    }
    area <- if (want("areaUnderTic") || want("ticQuantileRtFraction")) areaUnderTic(ms1) else NA_real_
    if (want("areaUnderTic")) {
        values[["areaUnderTic"]] <- area
    }
    rt <- rtime(ms1)
    # RT-quantile and 10x-change metrics require at least two MS1 rt.
    if (all(is.finite(rt)) && length(unique(rt)) > 1L) {
        if (want("areaUnderTicRtQuantiles")) {
            values[["areaUnderTicRtQuantiles"]] <- areaUnderTicRtQuantiles(ms1)
        }
        if (want("ticQuantileRtFraction") && is.finite(area) && area > 0) {
            values[["ticQuantileRtFraction"]] <- ticQuantileRtFraction(ms1)
        }
        if (want("ticQuartileToQuartileLogRatio")) {
            values[["ticQuartileToQuartileLogRatio"]] <- ticQuartileToQuartileLogRatio(ms1)
        }
        if (want("msSignal10xChange")) {
            values <- c(values, list(
                msSignal10xChange = msSignal10xChange(ms1, change = "jump"),
                msSignal10xChange = msSignal10xChange(ms1, change = "fall")
            ))
        }
    }
}

dictionary <- getCVDictionary("local")
terms <- dictionary[["CV"]]
cv_term <- function(accession) {
    term <- terms[match(accession, terms[["id"]]), ]
    if (is.na(term[["id"]]) || term[["obsolete"]]) stop("Invalid PSI-MS term: ", accession)
    term
}
metric <- function(result, method) {
    metric_id <- attr(result, method, exact = TRUE)
    if (is.null(metric_id)) stop("Missing MsQuality accession for ", method)
    if (!length(result) || !all(is.finite(result))) {
        message("Omitting undefined metric ", metric_id, " (", method, ")")
        return(NULL)
    }
    term <- cv_term(metric_id)
    unit_id <- term[["has_units"]]
    has_unit <- !is.na(unit_id) && nzchar(unit_id)

    if (has_unit) {
        unit_term <- cv_term(unit_id)
        unit <- MzQCcvParameter[["new"]](
            accession = unit_id,
            name = unit_term[["name"]]
        )
    } else {
        unit <- list()
    }

    MzQCqualityMetric[["new"]](
        accession = metric_id,
        name = term[["name"]],
        value = as.numeric(result),
        unit = unit
    )
}

converted <- Map(metric, values, names(values))
metrics <- Filter(Negate(is.null), unname(converted))

input_file <- MzQCinputFile[["new"]](
    name = basename(input),
    location = paste0("file:///", utils::URLencode(basename(input), reserved = TRUE)),
    fileFormat = MzQCcvParameter[["new"]](
      accession = "MS:1000584",
      name = cv_term("MS:1000584")[["name"]]
      )
)
software <- MzQCanalysisSoftware[["new"]](
    accession = "MS:4000151",
    name = cv_term("MS:4000151")[["name"]],
    version = as.character(packageVersion("MsQuality")),
    uri = "https://bioconductor.org/packages/MsQuality"
)

metadata <- MzQCmetadata[["new"]](
  label = label,
  inputFiles = list(input_file),
  analysisSoftware = list(software))

run <- MzQCrunQuality[["new"]](
  metadata = metadata,
  qualityMetrics = metrics)

cv_base <- sprintf("https://raw.githubusercontent.com/cran/rmzqc/%s/inst/cv/", packageVersion("rmzqc"))
vocabularies <- list(
    MzQCcontrolledVocabulary[["new"]](
      name = "Proteomics Standards Initiative Mass Spectrometry Ontology",
      uri = paste0(cv_base, "psi-ms.obo"),
      version = dictionary[["version"]]
    ),
    MzQCcontrolledVocabulary[["new"]](
      name = "Unit Ontology",
      uri = paste0(cv_base, "uo.obo"),
      version = "2014-04-09"
    )
)

doc <- MzQCmzQC[["new"]](
  version = "1.0.0",
  runQualities = list(run),
  controlledVocabularies = vocabularies
)

writeMZQC(paste0(prefix, ".mzQC"), doc)
