## Shared test inputs; also used by _data/make_expected.R, which froze
## the outputs of segmenTier 0.1.3.

## a slice of primseg436 that contains a stretch of nuisance positions
## (low/zero expression), from the CRAN example's region
slice_ts <- function() {
    tsd <- NULL
    utils::data("primseg436", package = "segmenTier", envir = environment())
    tsd[3900:4600, ]
}

process_slice <- function()
    processTimeseries(ts = slice_ts(), na2zero = TRUE, use.fft = TRUE,
                      dft.range = 1:7, dc.trafo = "ash", use.snr = TRUE)

## segmentation settings to freeze: the CRAN example's parameters for
## all three scoring functions, plus a smaller M with more segments
seg_cases <- function()
    list(icor = list(S = "icor", M = 100, E = 2, nui = 3),
         ccor = list(S = "ccor", M = 100, E = 2, nui = 3),
         ccls = list(S = "ccls", M = 100, E = 2, nui = 3),
         icor_M30 = list(S = "icor", M = 30, E = 2, nui = 3))

run_seg_case <- function(cset, case, ...)
    segmentClusters(seq = cset, S = case$S, M = case$M, E = case$E,
                    nui = case$nui, verb = 0, ...)$segments

## the settings of versions <= 0.1.4, used for the frozen results
legacy_seg_case <- function(cset, case, ...)
    run_seg_case(cset, case, Mn.fix = FALSE, min.len.fix = FALSE, ...)

expected_results <- function()
    readRDS(test_path("_data", "expected.rds"))
