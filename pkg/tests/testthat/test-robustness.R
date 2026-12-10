## Regression tests for the review of the 0.2 solver (Dec 2026):
## csim indexing without nuisance, ties under floating point, NA in
## csim, consistent defaults, n = 1, argument checks, batch settings.

test_that("csim is reduced to the clusters present, also without nuisance", {
    ## cluster 3 is incoherent (self-similarity -1)
    cs <- matrix(-0.5, 3, 3); diag(cs) <- c(1, 1, -1)
    sq <- c(2, 2, 2, 2, 3, 3, 3, 3)
    for (solver in c("viterbi", "recursion")) {
        ## until 0.1.4, rows/columns 1:2 were used for labels {2,3},
        ## and cluster 3 got the self-similarity of cluster 2
        sg <- segmentClusters(sq, csim = cs, S = "ccor", M = 0.5,
                              solver = solver, verb = 0,
                              rm.nui = FALSE)$segments
        expect_false(3 %in% sg[, "CL"], label = solver)
        ## the same with a leading nuisance position
        sg0 <- segmentClusters(c(0, sq), csim = cs, S = "ccor", M = 0.5,
                               Mn = 0.5, solver = solver, verb = 0,
                               rm.nui = FALSE)$segments
        expect_false(3 %in% sg0[, "CL"], label = solver)
        ## icor: a position x cluster matrix with columns for labels 1..3
        ic <- cbind(0, c(1, 1, 1, 1, -1, -1, -1, -1),
                    c(-1, -1, -1, -1, 1, 1, 1, 1))
        sg <- segmentClusters(sq, csim = ic, S = "icor", M = 0.5,
                              solver = solver, verb = 0)$segments
        expect_equal(unname(sg[, "CL"]), c(2, 3), label = solver)
    }
    ## a too small csim is an error, not an out-of-bounds read
    expect_error(segmentClusters(sq, csim = cs[1:2, 1:2], S = "ccor",
                                 verb = 0), "'csim' must have")
    expect_error(segmentClusters(sq, csim = ic[1:7, ], S = "icor",
                                 verb = 0), "'csim' must have")
})

test_that("ties within rounding error are broken by the multi rule", {
    ## decimal values: exact ties in real arithmetic, but not in
    ## floating point; the integer copy (x10) is exact
    set.seed(11)
    vals <- c(0.1, 0.2, 0.3, -0.1, -0.2, 0.7)
    for (rep in 1:60) {
        n <- sample(c(30, 200), 1); L <- sample(2:5, 1)
        seq <- sample(1:L, n, TRUE)
        csim <- matrix(sample(vals, n * L, TRUE), n, L)
        M <- sample(c(0.3, 0.6, 1.1), 1)
        legacy <- rep %% 3 == 0
        minlen <- sample(1:4, 1)
        multi <- sample(c("max", "min"), 1)
        run <- function(f, cs, M, Mn)
            f(seq, 1:L, "icor", cs, M = M, Mn = Mn, multi = multi,
              nuisance = 0, minlen = minlen, legacy = legacy)
        v <- run(calculateScoreViterbi, csim, M, 0.2)
        r <- run(calculateScore, csim, M, 0.2)
        exact <- run(calculateScoreViterbi, round(csim * 10), M * 10, 2)
        expect_identical(v$K, r$K)
        expect_identical(v$K, exact$K)
        bv <- backtrace(v$S, v$K, "max", nextmax = TRUE,
                        keep.single = !legacy, verb = FALSE)$segments
        br <- backtrace(r$S, r$K, "max", nextmax = TRUE,
                        keep.single = !legacy, verb = FALSE)$segments
        expect_identical(bv, br)
    }
})

test_that("both solvers give the same segments on primseg436 with ties", {
    ## the case of the review: the segment border moved by 62
    ## positions between the solvers, before ties used a tolerance
    tsd <- NULL
    utils::data("primseg436", package = "segmenTier", envir = environment())
    tset <- processTimeseries(ts = tsd, na2zero = TRUE,
                              use.fft = TRUE, dft.range = 1:7,
                              dc.trafo = "ash", use.snr = TRUE)
    set.seed(1)
    cset <- clusterTimeseries(tset, K = 8, verb = 0)
    ## M = 10 differed in 0.2 before the tie tolerance
    for (M in c(10, 30)) {
        g <- function(solver)
            segmentClusters(cset, S = "ccor", M = M, Mn = 20,
                            solver = solver, verb = 0, save.matrix = TRUE)
        a <- g("viterbi"); b <- g("recursion")
        expect_identical(a$segments, b$segments)
        expect_identical(a$SK[[1]]$K, b$SK[[1]]$K)
    }
})

test_that("NA in csim is an error", {
    ic <- matrix(c(1, 1, 1, 1, -1, -1, -1, -1,
                   -1, -1, -1, -1, 1, 1, 1, 1), 8, 2)
    ic[3, 1] <- NA
    sq <- c(1, 1, 1, 1, 2, 2, 2, 2)
    for (f in list(calculateScoreViterbi, calculateScore))
        expect_error(f(sq, 1:2, "icor", ic, M = 0.5, Mn = 0.5),
                     "NA or infinite")
    for (solver in c("viterbi", "recursion"))
        expect_error(segmentClusters(sq, csim = ic, S = "icor", M = 0.5,
                                     solver = solver, verb = 0),
                     "NA or infinite")
    ## negative similarities with a non-integer exponent give NaN
    cs <- matrix(c(1, -0.5, -0.5, 1), 2, 2)
    expect_error(segmentClusters(sq, csim = cs, S = "ccor", E = 1.5,
                                 verb = 0), "NA or infinite")
    ## NA at nuisance positions is fine: they are replaced by nui
    ic0 <- ic; ic0[3, ] <- NA
    sq0 <- sq; sq0[3] <- 0
    expect_s3_class(segmentClusters(sq0, csim = cbind(ic0), S = "icor",
                                    M = 0.5, verb = 0), "segments")
})

test_that("low-level defaults are those of segmentClusters", {
    exp <- expected_results()
    seq <- exp$cset$clusters[1:200, 1]
    seq <- match(seq, sort(unique(seq)))
    C <- sort(unique(seq))
    csim <- matrix(-1, length(C), length(C)); diag(csim) <- 1
    for (f in list(calculateScore, calculateScoreViterbi)) {
        a <- f(seq, C, "ccor", csim, M = 10, Mn = 2)
        b <- f(seq, C, "ccor", csim, M = 10, Mn = 2, multi = "max",
               nuisance = 0, fixMn = TRUE, minlen = 1, legacy = FALSE)
        expect_identical(a, b)
    }
    expect_identical(formals(segmentClusters)$Mn.fix, TRUE)
    expect_identical(formals(segmentClusters)$min.len, 1)
    expect_identical(formals(segmentClusters)$min.len.fix, TRUE)
})

test_that("n = 1 works in both solvers and rules", {
    ## until 0.1.4, the legacy recursion wrote S(1,c) out of bounds
    csim <- diag(3)
    for (f in list(calculateScore, calculateScoreViterbi))
        for (legacy in c(TRUE, FALSE)) {
            x <- f(1, 1:3, "ccor", csim, M = 1, Mn = 1, nuisance = -1,
                   legacy = legacy)
            expect_equal(x$S, matrix(c(0, -1, -1), 1))
            expect_equal(x$K, matrix(1, 1, 3))
        }
    for (solver in c("viterbi", "recursion")) {
        ## min.len rule: one segment of length 1
        sg <- segmentClusters(2, S = "ccls", M = 1, solver = solver,
                              verb = 0)$segments
        expect_equal(unname(sg[1, ]), c(2, 1, 1))
        ## legacy rule: the length-1 segment is dropped, as in 0.1.4
        sg <- segmentClusters(2, S = "ccls", M = 1, min.len.fix = FALSE,
                              solver = solver, verb = 0)$segments
        expect_null(sg)
    }
})

test_that("calculateScore checks its arguments like the Viterbi solver", {
    csim <- diag(2)
    for (f in list(calculateScore, calculateScoreViterbi)) {
        expect_error(f(c(1, 2, 1), 1:2, "xyz", csim, M = 1, Mn = 1),
                     "unknown scoring function")
        expect_error(f(c(1, 2, 1), 1:2, "ccor", csim, M = 1, Mn = 1,
                       multi = "foo"), "'multi' must be")
        expect_error(f(c(1, 2, 1), 1:2, "icor", csim, M = 1, Mn = 1),
                     "'csim' must have")
        expect_error(f(c(1, 3, 1), 1:2, "ccor", csim, M = 1, Mn = 1),
                     "cluster indices")
    }
})

test_that("segmentCluster.batch passes and records fixed settings", {
    exp <- expected_results()
    vs <- setVarySettings(E = 1, S = "ccor", M = 100, Mn = 20, nui = 1)
    b <- segmentCluster.batch(exp$cset, varySettings = vs, verb = 0,
                              min.len = 5, Mn.fix = FALSE,
                              solver = "recursion")
    expect_true(all(b$settings$min.len == 5))
    expect_true(all(!b$settings$Mn.fix))
    expect_true(all(b$settings$solver == "recursion"))
    expect_true(all(b$segments$end - b$segments$start + 1 >= 5))
})

test_that("nuisance gaps are exempt from min.len", {
    sq <- c(rep(1, 10), 0, 0, rep(1, 10), 0, rep(2, 10))
    for (solver in c("viterbi", "recursion")) {
        sg <- segmentClusters(sq, S = "ccls", M = 2, Mn = 0.1, nui = 3,
                              min.len = 3, rm.nui = FALSE, nextmax = FALSE,
                              solver = solver, verb = 0)$segments
        len <- sg[, "end"] - sg[, "start"] + 1
        ## short nuisance gaps are kept
        expect_equal(unname(len[sg[, "CL"] == 0]), c(2, 1), label = solver)
        ## all other segments obey min.len
        expect_true(all(len[sg[, "CL"] != 0] >= 3), label = solver)
    }
    ## a sequence shorter than min.len is fine if it can be nuisance
    expect_s3_class(segmentClusters(c(0, 1), S = "ccls", min.len = 3,
                                    verb = 0), "segments")
})
