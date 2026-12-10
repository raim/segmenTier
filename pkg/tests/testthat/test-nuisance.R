## The nuisance penalty Mn (see ?segmentClusters, argument Mn.fix).

test_that("Mn.fix=FALSE: Mn only matters for segments starting at 1", {
    exp <- expected_results()
    case <- seg_cases()$icor_M30
    ## the nuisance stretch lies inside the slice, not at position 1,
    ## so with the old behaviour Mn has no effect
    a <- legacy_seg_case(exp$cset, case)
    b <- segmentClusters(seq = exp$cset, S = "icor", M = 30, E = 2, nui = 3,
                         Mn = 1, Mn.fix = FALSE, min.len.fix = FALSE,
                         verb = 0)$segments
    expect_equal(a, b)
})

test_that("Mn.fix=TRUE: Mn penalizes every nuisance segment", {
    exp <- expected_results()
    seg <- function(Mn)
        segmentClusters(seq = exp$cset, S = "icor", M = 30, E = 2, nui = 3,
                        Mn = Mn, Mn.fix = TRUE, rm.nui = FALSE,
                        verb = 0)$segments
    ## a very high nuisance penalty removes the nuisance segment
    expect_false(0 %in% seg(1e6)[, "CL"])
    ## a low one keeps it
    expect_true(0 %in% seg(1)[, "CL"])
})

test_that("calculateScore: fixMn=FALSE is the old recursion", {
    exp <- expected_results()
    ## no nuisance in 1:200; map clusters to 1..L as segmentClusters does
    seq <- exp$cset$clusters[1:200, 1]
    seq <- match(seq, sort(unique(seq)))
    C <- sort(unique(seq))
    csim <- matrix(-1, length(C), length(C)); diag(csim) <- 1
    old <- calculateScore(seq, C, "ccor", csim, M = 10, Mn = 2,
                          fixMn = FALSE, legacy = TRUE)
    new <- calculateScore(seq, C, "ccor", csim, M = 10, Mn = 2,
                          nuisance = -1, fixMn = FALSE, legacy = TRUE)
    expect_equal(old, new)
    ## with fixMn and no nuisance column, Mn is not used at all
    f1 <- calculateScore(seq, C, "ccor", csim, M = 10, Mn = 2,
                         nuisance = -1, fixMn = TRUE, legacy = TRUE)
    f2 <- calculateScore(seq, C, "ccor", csim, M = 10, Mn = 9,
                         nuisance = -1, fixMn = TRUE, legacy = TRUE)
    expect_equal(f1, f2)
})
