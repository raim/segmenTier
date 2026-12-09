# segmenTier 0.1.4

## Bug fixes and new options

* `segmentClusters()`, `calculateScore()`: the nuisance-cluster penalty
  `Mn` was effectively unused. The recursion penalized every segment,
  including nuisance segments, by `M`; `Mn` entered only the score of
  segments starting at the first position, and was applied there to
  column 0 even when no nuisance cluster was present (then the first real
  cluster). New argument `Mn.fix` (`segmentClusters`) / `fixMn` and
  `nuisance` (`calculateScore`): with `Mn.fix = TRUE` every nuisance
  segment is penalized by `Mn` and all other segments by `M`, as described
  in Machné, Murray & Stadler (2017). The default `Mn.fix = FALSE` keeps
  the results of earlier versions.

## Other changes

* `processTimeseries(lambda != 1)` (amplitude Box-Cox transformation)
  failed in R >= 4.2 with "the condition has length > 1", because
  `class(x) == "matrix"` is no longer a single value; all `class()`
  comparisons now use `inherits()`.
* Package documentation via the roxygen `"_PACKAGE"` sentinel; this
  removes the R CMD check warnings about docType '_PACKAGE'.
* `citation("segmenTier")` cites Machné, Murray & Stadler (2017),
  Sci Rep 7:12355, and the package (CRAN DOI 10.32614/CRAN.package.segmenTier).
* testthat (edition 3) regression tests freeze the 0.1.3 outputs of
  `processTimeseries()` and `segmentClusters()` on a slice of `primseg436`.

# segmenTier 0.1.3 (not released on CRAN)

* Faster SNR calculation in `processTimeseries()`, much faster for long
  time series; the SNR function `get_snr()` is exported.
* Maintainer address updated.

# segmenTier 0.1.2

* More general defaults in `processTimeseries()` (`use.fft = FALSE`,
  `na2zero = FALSE`) allow to set up time series without any
  transformation for clustering.
* Documentation and vignette substantially reworked.
