## The Viterbi solver (calculateScoreViterbi) must give the same score
## matrix S, back-tracing matrix K and segments as the segment-level
## recursion (calculateScore), for the legacy length rule of versions
## <= 0.1.4 and for a minimal length of every segment (min.len).

## best score of all segmentations of 1..n by brute force, ending in
## cluster c; sig: n x L position scores; pf, ps: penalties of the
## first and of all later segments; legacy: segments >= 2, except the
## first one; otherwise segments of cluster c >= minlen[c]
brute_force <- function(sig, pf, ps, minlen = 1, legacy = FALSE) {
    minlen <- rep_len(minlen, ncol(sig))
    n <- nrow(sig); L <- ncol(sig)
    best <- rep(-Inf, L)
    rec <- function(start, prev, score, first) {
        if (start > n) {
            best[prev] <<- max(best[prev], score)
            return(invisible())
        }
        for (c in seq_len(L)) {
            if (!first && c == prev) next
            ml <- if (legacy) (if (first) 1 else 2) else minlen[c]
            if (start + ml - 1 > n) next
            for (end in (start + ml - 1):n)
                rec(end + 1, c,
                    score + sum(sig[start:end, c]) -
                        (if (first) pf[c] else ps[c]), FALSE)
        }
    }
    rec(1, 0, 0, TRUE)
    best
}

## random cluster sequence with a cluster-cluster similarity matrix
## (ccor) or random position-cluster similarities (icor)
random_case <- function(n, L, score, integer = FALSE) {
    seq <- sample(seq_len(L), n, replace = TRUE)
    if (score == "icor") {
        csim <- matrix(if (integer) sample(-2:2, n * L, replace = TRUE)
                       else runif(n * L, -1, 1), n, L)
        sig <- csim
    } else {
        csim <- matrix(if (integer) sample(-2:2, L * L, replace = TRUE)
                       else runif(L * L, -1, 1), L, L)
        diag(csim) <- if (integer) 2 else 1
        sig <- csim[seq, , drop = FALSE]
    }
    list(seq = seq, C = seq_len(L), csim = csim, sig = sig)
}

solvers_agree <- function(x, score, M, Mn, nuisance, fixMn, minlen,
                          legacy, multi) {
    a <- calculateScoreViterbi(x$seq, x$C, score, x$csim, M = M, Mn = Mn,
                               multi = multi, nuisance = nuisance,
                               fixMn = fixMn, minlen = minlen,
                               legacy = legacy)
    b <- calculateScore(x$seq, x$C, score, x$csim, M = M, Mn = Mn,
                        multi = multi, nuisance = nuisance,
                        fixMn = fixMn, minlen = minlen, legacy = legacy)
    expect_equal(a$S, b$S, tolerance = 1e-12)
    expect_identical(a$K, b$K)
    expect_identical(a$S1, b$S1)
    invisible(a)
}

test_that("Viterbi and recursion agree on random cases", {
    set.seed(42)
    for (rep in 1:60) {
        n <- sample(c(2:12, 50, 200), 1)
        L <- sample(1:5, 1)
        score <- sample(c("icor", "ccor"), 1)
        x <- random_case(n, L, score, integer = rep %% 2 == 0)
        legacy <- rep %% 3 == 0
        minlen <- if (legacy) 1 else sample(1:min(n, 6), 1)
        for (fixMn in c(FALSE, TRUE))
            for (multi in c("max", "min"))
                solvers_agree(x, score, M = sample(c(0, 1, 3, 10), 1),
                              Mn = sample(c(0, 1, 2), 1),
                              nuisance = sample(c(-1, 0), 1), fixMn = fixMn,
                              minlen = minlen, legacy = legacy,
                              multi = multi)
    }
})

test_that("Viterbi finds the brute-force optimum", {
    set.seed(7)
    for (rep in 1:40) {
        n <- sample(1:8, 1)
        L <- sample(1:3, 1)
        x <- random_case(n, L, sample(c("icor", "ccor"), 1))
        score <- if (identical(x$sig, x$csim)) "icor" else "ccor"
        M <- runif(1, 0, 2); Mn <- runif(1, 0, 1)
        fixMn <- rep %% 2 == 0
        nuisance <- sample(c(-1, 0), 1)  # 0-based column, -1: none
        pf <- ps <- rep(M, L)
        if (fixMn) { if (nuisance == 0) pf[1] <- ps[1] <- Mn }
        else pf[1] <- Mn
        legacy <- rep %% 4 == 1
        minlen <- if (legacy) 1 else sample(1:3, 1)
        ## the nuisance cluster is exempt from minlen
        mlc <- rep(minlen, L)
        if (nuisance == 0) mlc[1] <- 1
        for (f in list(calculateScoreViterbi, calculateScore)) {
            v <- f(x$seq, x$C, score, x$csim, M = M, Mn = Mn,
                   nuisance = nuisance, fixMn = fixMn,
                   minlen = minlen, legacy = legacy)
            ## all prefixes, not only the whole sequence
            for (i in seq_len(n))
                expect_equal(v$S[i, ],
                             brute_force(x$sig[1:i, , drop = FALSE], pf, ps,
                                         minlen = mlc, legacy = legacy),
                             tolerance = 1e-12,
                             label = paste("rep", rep, "prefix", i))
        }
    }
})

test_that("segmentClusters: same segments with both solvers", {
    exp <- expected_results()
    cases <- seg_cases()
    for (id in names(cases))
        for (Mn.fix in c(FALSE, TRUE))
            for (min.len in list(NA, 1, 3, 20))
                for (nextmax in c(TRUE, FALSE)) {
                    seg <- function(solver)
                        run_seg_case(exp$cset, cases[[id]], solver = solver,
                                     Mn.fix = Mn.fix, nextmax = nextmax,
                                     min.len = ifelse(is.na(min.len), 1,
                                                      min.len),
                                     min.len.fix = !is.na(min.len),
                                     rm.nui = FALSE)
                    expect_identical(seg("viterbi"), seg("recursion"),
                                     label = paste(id, Mn.fix, min.len,
                                                   nextmax))
                }
})

test_that("min.len applies to every segment", {
    ## a sequence with single-position clusters, which a high min.len
    ## must absorb into longer segments
    sq <- c(rep(1, 10), 2, rep(1, 10), rep(3, 3), rep(1, 10))
    for (ml in c(1, 2, 4, 8)) {
        sg <- segmentClusters(sq, S = "ccls", M = 0.5, min.len = ml,
                              rm.nui = FALSE, nextmax = FALSE,
                              verb = 0)$segments
        expect_true(all(sg[, "end"] - sg[, "start"] + 1 >= ml))
    }
    ## with min.len=1 and a small penalty, length-1 segments are found
    sg <- segmentClusters(sq, S = "ccls", M = 0.5, min.len = 1,
                          rm.nui = FALSE, nextmax = FALSE,
                          verb = 0)$segments
    expect_true(any(sg[, "end"] == sg[, "start"]))
    ## but not with the legacy rule (except possibly at the first position)
    sg <- segmentClusters(sq, S = "ccls", M = 0.5, min.len.fix = FALSE,
                          rm.nui = FALSE, nextmax = FALSE,
                          verb = 0)$segments
    expect_false(any((sg[, "end"] == sg[, "start"])[sg[, "start"] > 1]))
})

test_that("Viterbi solver handles short sequences and one cluster", {
    csim <- matrix(c(1, -1, -1, 1), 2, 2)
    one <- calculateScoreViterbi(1, 1:2, "ccor", csim, M = 1, Mn = 1)
    expect_equal(dim(one$S), c(1, 2))
    expect_equal(one$S[1, ], c(0, -2))
    v <- calculateScoreViterbi(c(1, 1, 1), 1, "ccor", matrix(1), M = 1,
                               Mn = 1, minlen = 2, legacy = FALSE,
                               nuisance = -1)
    expect_equal(v$S[, 1], c(-Inf, 1, 2))
    expect_true(is.na(v$K[1, 1]))
    expect_error(calculateScoreViterbi(c(1, 3), 1:2, "ccor", csim,
                                       M = 1, Mn = 1),
                 "cluster indices")
    expect_error(calculateScoreViterbi(c(1, 2), 1:2, "icor", csim[1, , drop = FALSE],
                                       M = 1, Mn = 1),
                 "'csim' must have")
})
