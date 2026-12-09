## Submission

segmenTier 0.1.4: bug fix and maintenance release, the first update since
0.1.2 (2019). See NEWS.md.

## Maintainer change

The maintainer is the same person; only the e-mail address changed, from
raim@tbi.univie.ac.at (no longer valid) to rainer.machne@gmail.com.
<!-- confirm from the old address if CRAN asks, or explain that it is gone -->

## R CMD check results

0 errors | 0 warnings | 1 note

* Local: Ubuntu 24.04, R 4.3.3, `R CMD check --as-cran`, Bioconductor
  suggests (flowClust, flowMerge, flowCore) installed.
* GitHub Actions (r-lib/actions): ubuntu-latest (release, devel),
  macos-latest (release), windows-latest (release): all OK.
* win-builder (R-devel): 1 NOTE, CRAN incoming feasibility:

  - New maintainer: same person, new address (see above); the old
    address raim@tbi.univie.ac.at is no longer reachable.
  - "No Authors@R field": fixed, DESCRIPTION now uses Authors@R.
  - https://stackoverflow.com/a/33202188 may return 403 to automated
    URL checks; the link works in a browser.

## Reverse dependencies

None on CRAN.
