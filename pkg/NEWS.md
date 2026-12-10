# segmenTier 0.1.4.9000 (development version of 0.2)

## New solver

* `segmentClusters()` uses a new dynamic programming solver by default,
  `calculateScoreViterbi()`, a recursion over positions instead of
  segments. Since all scoring functions ("icor", "ccor", "ccls") are
  sums of position scores, it finds the same optimum and the same
  segments as the original recursion, in O(nL) instead of O(n^2 L^2)
  time for n positions and L clusters: the maximum over the previous
  cluster needs only the best and the second-best score of the previous
  position. On primseg436 it is 75x faster at n = 7,624 and 500x
  faster at n = 30,496, and it segments n = 7.8 million positions in
  9 seconds. New argument `solver` (`"auto"`, `"viterbi"`,
  `"recursion"`) selects it; `"recursion"` runs `calculateScore()`.
  Both solvers return the same `S` and `K` matrices, up to floating
  point rounding, and use the same `backtrace()`.

## Changed defaults (use `Mn.fix = FALSE, min.len.fix = FALSE` for 0.1.x results)

* `Mn.fix = TRUE` is now the default: every nuisance segment is
  penalized by `Mn`, see 0.1.4.
* New arguments `min.len` and `min.len.fix`: with `min.len.fix = TRUE`
  (default) every segment has a length of at least `min.len` (default
  1, as in eq. 3 of Machné, Murray & Stadler 2017). Versions <= 0.1.4
  had, by accident, a minimal length of 2 for all segments except the
  first one, which could have length 1; `min.len.fix = FALSE` keeps
  this rule. `calculateScore()` and `calculateScoreViterbi()` have the
  corresponding arguments `minlen` and `legacy` (default `legacy =
  TRUE`, as before).
* `backtrace()`: new argument `keep.single`; length-1 segments were
  removed with a warning, and are now kept when `min.len.fix = TRUE`.
* On the CRAN example and the test data, the new defaults give the same
  segments as 0.1.4.

## Other changes

* `calculateScore()` stored the total score `S(i,c)` as a single
  precision float, which rounded scores (relative errors up to 1e-6
  that accumulated along the sequence) and could change the choice
  between tied starts `K(i,c)`. It now uses double precision. On the
  test data no segment changes.
* `calculateScore()`: `M` and `Mn` were truncated to integers; they are
  now used as given.
* `segmentCluster.batch()` passes further arguments (`...`), e.g.
  `Mn.fix`, `min.len` or `solver`, to `segmentClusters()`.
* `segmentClusters()` checks `Mn.fix`, `min.len.fix` and `min.len`.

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
  in Machné, Murray & Stadler (2017). In 0.1.4 the fix is opt-in: the
  default `Mn.fix = FALSE` keeps the results of earlier versions. It is
  planned to become the default in segmenTier 0.2, when segmentation moves
  onto the dpseg core. On the CRAN example and the vignette data the fix
  changes no segment; without a nuisance cluster, results can change.

* `segmentClusters()` now checks its arguments: an unknown `S`, `multi`
  or `multib` (e.g. a typo) is an error instead of silently running
  another variant; `M` and `Mn` must be single finite non-negative
  numbers; `seq` must be an integer cluster sequence or a `clustering`
  object.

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
