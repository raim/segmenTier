# segmenTier 0.1.4.9000 (development version of 0.2)

**Results change.** The new defaults (`Mn.fix = TRUE`, `min.len = 1`,
`min.len.fix = TRUE`) give different segments for many inputs, in
particular with a nuisance cluster or short segments; e.g. 91 of 100
random blocky cluster sequences with nuisance segmented differently
(ccls, M = 3, Mn = 1). The CRAN example and the test data happen to give
the same segments. Use `Mn.fix = FALSE, min.len.fix = FALSE` to
reproduce 0.1.x; the bug fixes below can still change results in rare
cases.

## Bug fixes

* `segmentClusters()`: without a nuisance cluster (no 0 or NA in
  `seq`), the similarity matrix `csim` was not reduced to the clusters
  present in `seq`. Cluster labels were remapped to 1..L, but `csim`
  kept its original rows and columns, so clusters were scored with the
  similarities of other clusters, whenever a cluster label (e.g. 1) was
  missing from `seq`, for "icor" and "ccor" (since 0.1). This happens,
  for example, when a subrange of a genome-wide clustering is segmented
  and has no nuisance position. With a `csim` smaller than the largest
  label, the recursion read out of bounds. `csim` is now always
  reduced, and its size is checked.
* Ties: the two solvers sum the same terms in a different order, so
  start positions with equal scores in exact arithmetic differed by
  rounding errors, and the `multi` rule was applied to rounding noise.
  This changed segments, e.g. on primseg436 with K = 8, ccor, M = 10.
  `calculateScore()`, `calculateScoreViterbi()` and `backtrace()` now
  treat scores within a relative tolerance of 1e-9 as ties; then both
  solvers give identical `K` and segments, and follow `multi` exactly.
* NA or infinite values in `csim` (also NaN from negative similarities
  with a non-integer `E`) are an error. Before, one NA silently removed
  a cluster from the rest of the sequence.
* `calculateScore()` with the legacy rule wrote out of bounds for a
  sequence of length 1. Sequences of length 1 now work in both solvers.
* `calculateScore()` checks its arguments like `calculateScoreViterbi()`:
  an unknown `score` or `multi`, a too small `csim` and cluster indices
  outside `csim` are errors (an unknown `multi` was silently "min").

## New solver

* `segmentClusters()` uses a new dynamic programming solver by default,
  `calculateScoreViterbi()`, a recursion over positions instead of
  segments. Since all scoring functions ("icor", "ccor", "ccls") are
  sums of position scores, it finds the same optimum and the same
  segments as the original recursion (up to rounding, see ties below),
  in O(nL) instead of O(n^2 L^2)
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
  1, as in eq. 3 of Machné, Murray & Stadler 2017), except nuisance
  segments, which may be shorter, as gaps between segments. Versions <= 0.1.4
  had, by accident, a minimal length of 2 for all segments except the
  first one, which could have length 1; `min.len.fix = FALSE` keeps
  this rule. `calculateScore()` and `calculateScoreViterbi()` have the
  corresponding arguments `minlen` and `legacy`.
* The low-level functions `calculateScore()` and
  `calculateScoreViterbi()` have the same defaults as
  `segmentClusters()`: `fixMn = TRUE, minlen = 1, legacy = FALSE`.
  Pass `fixMn = FALSE, legacy = TRUE` for the recursion of 0.1.x.
* `backtrace()`: new argument `keep.single`; length-1 segments were
  removed with a warning, and are now kept when `min.len.fix = TRUE`.

## Other changes

* `calculateScore()` stored the total score `S(i,c)` as a single
  precision float, which rounded scores (relative errors up to 1e-6
  that accumulated along the sequence) and could change the choice
  between tied starts `K(i,c)`. It now uses double precision. On the
  test data no segment changes.
* `calculateScore()`: `M` and `Mn` were truncated to integers; they are
  now used as given.
* `segmentCluster.batch()` passes further arguments (`...`), e.g.
  `Mn.fix`, `min.len` or `solver`, to `segmentClusters()`, and records
  them in `$settings`.
* Documentation: the defaults of `multi` and `multib` are "max".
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
