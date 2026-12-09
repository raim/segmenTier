## Regenerates the frozen results in expected.rds from the INSTALLED
## segmenTier. Run only for intended changes, from pkg/:
##   Rscript tests/testthat/_data/make_expected.R
## The clustering is stored as an input fixture (kmeans is random and may
## differ between platforms), so segmentation tests do not depend on it.
library(segmenTier)
library(testthat)
source(file.path("tests", "testthat", "helper-data.R"))
test_path <- function(...) file.path("tests", "testthat", ...)

tset <- process_slice()
set.seed(1)
cset <- clusterTimeseries(tset, K = 6, nstart = 10, verb = 0)

expected <- list(
    meta = list(segmenTier_version = as.character(packageVersion("segmenTier")),
                R_version = R.version.string, created = format(Sys.time())),
    tset = tset[c("dat", "tot", "zero.vals", "rm.vals", "low.vals", "id")],
    cset = cset,
    segments = lapply(seg_cases(), function(case) run_seg_case(cset, case)))
saveRDS(expected, test_path("_data", "expected.rds"), version = 2)
