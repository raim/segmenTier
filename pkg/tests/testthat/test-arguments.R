## argument checks in segmentClusters(); errors are raised before any
## computation, so a toy cluster sequence suffices
sq <- rep(c(1, 2, 1, 3), each = 10)

test_that("unknown scoring functions and multi/multib values are rejected", {
    expect_error(segmentClusters(sq, S = "iccor", verb = 0), "should be one of")
    expect_error(segmentClusters(sq, S = "ccls", multi = "mx", verb = 0),
                 "should be one of")
    expect_error(segmentClusters(sq, S = "ccls", multib = "skp", verb = 0),
                 "should be one of")
})

test_that("M and Mn must be single finite non-negative numbers", {
    expect_error(segmentClusters(sq, S = "ccls", M = -1, verb = 0),
                 "'M' must be a single finite non-negative number")
    expect_error(segmentClusters(sq, S = "ccls", M = c(10, 20), verb = 0),
                 "'M' must be")
    expect_error(segmentClusters(sq, S = "ccls", Mn = NA, verb = 0),
                 "'Mn' must be")
    expect_error(segmentClusters(sq, S = "ccls", Mn = "20", verb = 0),
                 "'Mn' must be")
})

test_that("seq must be an integer cluster sequence or a clustering", {
    expect_error(segmentClusters(as.character(sq), S = "ccls", verb = 0),
                 "'seq' must be")
    expect_error(segmentClusters(sq + 0.5, S = "ccls", verb = 0),
                 "'seq' must be")
    expect_s3_class(segmentClusters(sq, S = "ccls", M = 3, verb = 0),
                    "segments")
})

test_that("min.len, min.len.fix, Mn.fix and solver are checked", {
    expect_error(segmentClusters(sq, S = "ccls", min.len = 0, verb = 0),
                 "'min.len' must be")
    expect_error(segmentClusters(sq, S = "ccls", min.len = 1.5, verb = 0),
                 "'min.len' must be")
    expect_error(segmentClusters(sq, S = "ccls", min.len = 41, verb = 0),
                 "shorter than 'min.len'")
    expect_error(segmentClusters(sq, S = "ccls", min.len.fix = NA, verb = 0),
                 "'min.len.fix' must be")
    expect_error(segmentClusters(sq, S = "ccls", Mn.fix = "yes", verb = 0),
                 "'Mn.fix' must be")
    expect_error(segmentClusters(sq, S = "ccls", solver = "fast", verb = 0),
                 "should be one of")
    ## the legacy length rule ignores min.len
    expect_s3_class(segmentClusters(sq, S = "ccls", min.len = 41,
                                    min.len.fix = FALSE, M = 3, verb = 0),
                    "segments")
})
