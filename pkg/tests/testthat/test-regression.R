## Freeze the outputs of segmenTier 0.1.3 (see _data/make_expected.R).

test_that("processTimeseries reproduces the frozen DFT processing", {
    exp <- expected_results()$tset
    tset <- process_slice()
    expect_s3_class(tset, "timeseries")
    expect_equal(tset$id, exp$id)
    expect_equal(tset$dat, exp$dat, tolerance = 1e-8)
    expect_equal(tset$tot, exp$tot)
    expect_equal(tset$zero.vals, exp$zero.vals)
    expect_equal(tset$rm.vals, exp$rm.vals)
    expect_equal(tset$low.vals, exp$low.vals)
})

test_that("processTimeseries options: raw data, no DFT", {
    tset <- processTimeseries(ts = slice_ts(), na2zero = TRUE,
                              use.fft = FALSE, trafo = "log_1")
    expect_equal(dim(tset$dat), dim(slice_ts()))
    expect_null(tset$dft)
})

test_that("clusterTimeseries returns a clustering of the slice", {
    tset <- process_slice()
    set.seed(1)
    cset <- clusterTimeseries(tset, K = 6, nstart = 10, verb = 0)
    expect_s3_class(cset, "clustering")
    expect_equal(nrow(cset$clusters), nrow(slice_ts()))
    ## nuisance (0) exactly where processTimeseries removed values
    expect_equal(cset$clusters[, 1] == 0, tset$rm.vals, ignore_attr = TRUE)
    expect_setequal(unique(cset$clusters[cset$clusters[, 1] != 0, 1]), 1:6)
})

test_that("segmentClusters reproduces frozen segments (legacy settings)", {
    exp <- expected_results()
    cases <- seg_cases()
    for (id in names(cases))
        for (solver in c("viterbi", "recursion"))
            expect_equal(legacy_seg_case(exp$cset, cases[[id]],
                                         solver = solver),
                         exp$segments[[id]],
                         label = paste(id, solver))
})

test_that("segmentClusters with a plain cluster vector and ccls", {
    exp <- expected_results()
    seq <- exp$cset$clusters[, 1]
    expect_equal(segmentClusters(seq = seq, S = "ccls", M = 100, E = 2,
                                 nui = 3, Mn.fix = FALSE, min.len.fix = FALSE,
                                 verb = 0)$segments,
                 exp$segments$ccls)
})
