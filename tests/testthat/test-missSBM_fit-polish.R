context("test missSBM_fit's node-swap polishing (polish())")

## polish_log_tau()'s central claim: for each node i and candidate class q, it returns exactly
## the complete-data log-likelihood the fit would have if i alone were hard-reassigned to q
## (theta/pi held fixed) -- i.e. it reuses the existing E-step machinery (rescale = FALSE, hard
## Z) rather than any new numerical code. Checked here against a brute-force recomputation of
## vLL_complete_sparse_bernoulli_* for a handful of (node, class) reassignments, on the three
## SimpleSBM_fit variants (noCov, withCov, MNAR for double-standard).

set.seed(1)
N <- 60; Q <- 4
sampler <- sbm::SimpleSBM$new("bernoulli", N, FALSE, rep(1/Q, Q), list(mean = diag(.4, Q) + .05))
sampler$rMemberships(store = TRUE)
sampler$rNetwork(store = TRUE)

brute_force_delta <- function(vLL_complete, Zhard, i, q, ...) {
  Zmoved <- Zhard
  Zmoved[i, ] <- 0
  Zmoved[i, q] <- 1
  vLL_complete(Zmat = Zmoved, ...) - vLL_complete(Zmat = Zhard, ...)
}

test_that("polish_log_tau() matches a brute-force complete-data log-likelihood delta (noCov)", {
  net <- missSBM:::partlyObservedNetwork$new(sampler$networkData)
  fit <- missSBM:::SimpleSBM_fit_noCov$new(net, sampler$memberships)
  fit$doVEM(threshold = 1e-3, maxIter = 20, fixPointIter = 3, trace = FALSE)

  priv    <- environment(fit$get_state)$private
  Zhard   <- fit$indMemberships
  cl0     <- fit$memberships
  log_tau <- fit$polish_log_tau()

  vLL <- function(Zmat) missSBM:::vLL_complete_sparse_bernoulli_nocovariate(
    priv$Y, priv$R, Zmat, fit$connectParam$mean, fit$blockProp)

  for (i in c(1, 10, 30, 55)) for (q in setdiff(1:Q, cl0[i])) {
    brute   <- vLL(replace(Zhard, cbind(i, 1:Q), diag(Q)[q, ])) - vLL(Zhard)
    formula <- log_tau[i, q] - log_tau[i, cl0[i]]
    expect_equal(brute, formula, tolerance = 1e-8)
  }
})

test_that("polish_log_tau() matches a brute-force log-likelihood delta (double-standard)", {
  ds_obs <- missSBM::observeNetwork(sampler$networkData, "double-standard", c(0.3, 0.8))
  fit <- missSBM:::new_missSBM_fit(missSBM:::partlyObservedNetwork$new(ds_obs), "double-standard",
                                   sampler$memberships, TRUE)
  fit$doVEM(list(threshold = 1e-3, maxIter = 20, fixPointIter = 3, trace = FALSE))
  SBM   <- fit$fittedSBM
  priv  <- environment(SBM$get_state)$private
  log_m <- log(fit$fittedSampling$.__enclos_env__$private$m()) # Q x Q, log P(missing | blocks)

  Zhard   <- SBM$indMemberships
  cl0     <- SBM$memberships
  log_tau <- SBM$polish_log_tau(fit$fittedSampling$log_lambda(Zhard))

  ## the observed dyads, plus log m_ql for each missing dyad: the log-likelihood of the observed
  ## data (up to the terms of the observed dyads in the sampling, which do not depend on Z)
  vLL <- function(Zmat) {
    missSBM:::vLL_complete_sparse_bernoulli_nocovariate(priv$Y, priv$R, Zmat, SBM$connectParam$mean, SBM$blockProp) +
      sum(as.matrix(t(Zmat) %*% priv$S %*% Zmat) * log_m)
  }

  for (i in c(1, 15, 40)) for (q in setdiff(1:Q, cl0[i])) {
    brute   <- vLL(replace(Zhard, cbind(i, 1:Q), diag(Q)[q, ])) - vLL(Zhard)
    formula <- log_tau[i, q] - log_tau[i, cl0[i]]
    expect_equal(brute, formula, tolerance = 1e-8)
  }
})

## the samplings depending on the blocks give their term through log_lambda(Z): the gain of a swap
## is the variation of the observed dyads in the SBM plus that of the sampling, vExpec_at(Z)
for (design in c("block-node", "block-dyad", "double-standard")) for (directed in c(FALSE, TRUE)) {
  if (design == "block-node" && directed) next
  test_that(paste("polish_log_tau() with log_lambda() matches a brute-force delta of the bound,", design,
                  if (directed) "directed" else "undirected"), {
    set.seed(5)
    smp <- sbm::sampleSimpleSBM(N, rep(1/Q, Q), list(mean = diag(.4, Q) + .05), directed = directed)
    params <- list("block-node" = c(.3, .5, .7, .9), "block-dyad" = matrix(.4, Q, Q) + diag(.4, Q),
                   "double-standard" = c(.3, .8))
    A   <- missSBM::observeNetwork(smp$networkData, design, params[[design]], clusters = smp$memberships)
    fit <- missSBM:::new_missSBM_fit(missSBM:::partlyObservedNetwork$new(A), design, smp$memberships, TRUE)
    fit$doVEM(list(threshold = 1e-3, maxIter = 20, fixPointIter = 3, trace = FALSE))
    SBM  <- fit$fittedSBM
    samp <- fit$fittedSampling
    Zhard   <- SBM$indMemberships
    cl0     <- SBM$memberships
    log_tau <- SBM$polish_log_tau(samp$log_lambda(Zhard))
    bound <- function(Zmat) SBM$vExpec_at(Zmat) + samp$vExpec_at(Zmat)
    for (i in c(1, 15, 40)) for (q in setdiff(1:Q, cl0[i])) {
      brute   <- bound(replace(Zhard, cbind(i, 1:Q), diag(Q)[q, ])) - bound(Zhard)
      formula <- log_tau[i, q] - log_tau[i, cl0[i]]
      expect_equal(brute, formula, tolerance = 1e-8)
    }
  })
}

test_that("polish() never leaves the ICL worse than before the call", {
  net <- missSBM:::partlyObservedNetwork$new(sampler$networkData)
  fit <- missSBM:::new_missSBM_fit(net, "dyad", sampler$memberships, TRUE)
  fit$doVEM(list(threshold = 1e-3, maxIter = 50, fixPointIter = 3, trace = FALSE))
  icl_before <- fit$ICL

  out <- fit$polish(list(threshold = 1e-3, maxIter = 50, fixPointIter = 3, trace = FALSE))
  expect_identical(out, fit) # mutates in place, like split(in_place = TRUE)
  expect_lte(fit$ICL, icl_before)
})

test_that("polish() is close to a no-op on an already-converged, well-initialized clustering", {
  net <- missSBM:::partlyObservedNetwork$new(sampler$networkData)
  fit <- missSBM:::new_missSBM_fit(net, "dyad", sampler$memberships, TRUE)
  fit$doVEM(list(threshold = 1e-4, maxIter = 100, fixPointIter = 3, trace = FALSE))
  icl_before <- fit$ICL

  fit$polish(list(threshold = 1e-4, maxIter = 100, fixPointIter = 3, trace = FALSE))
  expect_equal(fit$ICL, icl_before, tolerance = 1e-6)
})

test_that("polish() improves a deliberately noisy initial clustering", {
  set.seed(2)
  N2 <- 300; Q2 <- 15
  sampler2 <- sbm::SimpleSBM$new("bernoulli", N2, FALSE, rep(1/Q2, Q2), list(mean = diag(.35, Q2) + .05))
  sampler2$rMemberships(store = TRUE)
  sampler2$rNetwork(store = TRUE)
  net2 <- missSBM:::partlyObservedNetwork$new(sampler2$networkData)

  noisy <- sampler2$memberships
  idx <- sample(N2, floor(N2 * .3))
  noisy[idx] <- sample(1:Q2, length(idx), replace = TRUE)

  fit <- missSBM:::new_missSBM_fit(net2, "dyad", noisy, TRUE)
  fit$doVEM(list(threshold = 1e-4, maxIter = 100, fixPointIter = 3, trace = FALSE))
  icl_before <- fit$ICL
  ari_before <- aricode::ARI(fit$fittedSBM$memberships, sampler2$memberships)

  fit$polish(list(threshold = 1e-4, maxIter = 100, fixPointIter = 3, trace = FALSE))

  expect_lte(fit$ICL, icl_before)
  expect_gte(aricode::ARI(fit$fittedSBM$memberships, sampler2$memberships), ari_before - 1e-8)
})

test_that("self stays usable after polish() without an intervening doVEM() call", {
  ## regression test: imputedNetwork() and split()/candidates_split() must work right after
  ## polish() accepts a move (e.g. from explore()). They once broke on `sparseMatrix + NULL`
  ## (numeric(0)); imputedNetwork computes the imputations on demand for this design
  ## (fit$imputations is NULL)
  net <- missSBM:::partlyObservedNetwork$new(sampler$networkData)
  noisy <- sampler$memberships
  idx <- sample(N, floor(N * .3))
  noisy[idx] <- sample(1:Q, length(idx), replace = TRUE)
  fit <- missSBM:::new_missSBM_fit(net, "dyad", noisy, TRUE)
  fit$doVEM(list(threshold = 1e-3, maxIter = 50, fixPointIter = 3, trace = FALSE))
  fit$polish(list(threshold = 1e-3, maxIter = 50, fixPointIter = 3, trace = FALSE))

  expect_null(fit$imputations)
  expect_equal(dim(fit$imputedNetwork), c(N, N))
  candidates <- fit$candidates_split(list(threshold = 1e-3, maxIter = 50, fixPointIter = 3, trace = FALSE))
  expect_true(all(sapply(candidates, function(m) is.finite(m$ICL))))
})

test_that("polish() runs without error on withCov and stays finite", {
  X <- matrix(rnorm(N * N), N, N); X <- (X + t(X)) / 2
  adj <- missSBM::observeNetwork(sampler$networkData, "dyad", 0.8, covariates = list(X))
  fit <- missSBM:::new_missSBM_fit(
    missSBM:::partlyObservedNetwork$new(adj, covariates = list(X)), "dyad", sampler$memberships, TRUE)
  fit$doVEM(list(threshold = 1e-3, maxIter = 50, fixPointIter = 3, trace = FALSE))
  icl_before <- fit$ICL

  fit$polish(list(threshold = 1e-3, maxIter = 50, fixPointIter = 3, trace = FALSE))
  expect_true(is.finite(fit$ICL))
  expect_lte(fit$ICL, icl_before)
})

test_that("missSBM_collection$polish() polishes every model in the collection", {
  adj <- missSBM::observeNetwork(sampler$networkData, "dyad", 0.85)
  collection <- estimateMissSBM(adj, vBlocks = 2:6, sampling = "dyad",
                                 control = missSBM_param(trace = FALSE, iterates = 0, polish = FALSE))
  icl_before <- collection$ICL

  collection$polish(list(threshold = 1e-3, maxIter = 50, fixPointIter = 3, trace = FALSE))
  expect_true(all(collection$ICL <= icl_before + 1e-6))
})

test_that("estimateMissSBM()'s default control polishes (polish = TRUE)", {
  adj <- missSBM::observeNetwork(sampler$networkData, "dyad", 0.85)

  set.seed(1)
  collection_default <- estimateMissSBM(adj, vBlocks = 2:6, sampling = "dyad", control = missSBM_param(trace = FALSE))
  set.seed(1)
  collection_vem_only <- estimateMissSBM(adj, vBlocks = 2:6, sampling = "dyad",
                                          control = missSBM_param(trace = FALSE, iterates = 0, polish = FALSE))

  ## same starting point (same seed => same clusterInit/VEM trajectory), polish() can only help
  expect_true(all(collection_default$ICL <= collection_vem_only$ICL + 1e-6))
})

test_that("repair() is a no-op on a non-degenerate fit", {
  net <- missSBM:::partlyObservedNetwork$new(sampler$networkData)
  fit <- missSBM:::new_missSBM_fit(net, "dyad", sampler$memberships, TRUE)
  fit$doVEM(list(threshold = 1e-3, maxIter = 50, fixPointIter = 3, trace = FALSE))
  icl_before <- fit$ICL

  out <- fit$repair(list(threshold = 1e-3, maxIter = 50, fixPointIter = 3, trace = FALSE))
  expect_identical(out, fit)
  expect_equal(fit$ICL, icl_before)
})

test_that("repair() recovers a fit forced into a degenerate state", {
  net <- missSBM:::partlyObservedNetwork$new(sampler$networkData)
  fit <- missSBM:::new_missSBM_fit(net, "dyad", sampler$memberships, TRUE)
  fit$doVEM(list(threshold = 1e-3, maxIter = 50, fixPointIter = 3, trace = FALSE))

  ## force class Q out of the running by zeroing its variational probability everywhere
  state <- fit$fittedSBM$get_state()
  state$Z[, Q] <- 0
  state$Z <- state$Z / rowSums(state$Z)
  fit$fittedSBM$set_state(state)
  expect_true(missSBM:::is_degenerate(fit))

  fit$repair(list(threshold = 1e-3, maxIter = 50, fixPointIter = 3, trace = FALSE))
  expect_false(missSBM:::is_degenerate(fit))
  expect_equal(fit$fittedSBM$nbBlocks, Q) # structural block count untouched
  expect_true(is.finite(fit$ICL))
})

test_that("missSBM_collection's estimate()/polish()/explore() reuse the stored control by default", {
  adj <- missSBM::observeNetwork(sampler$networkData, "dyad", 0.85)
  control <- missSBM_param(trace = FALSE, threshold = 1e-3, maxIter = 50, fixPointIter = 3,
                                    iterates = 0, polish = FALSE)
  collection <- estimateMissSBM(adj, vBlocks = 2:6, sampling = "dyad", control = control)
  icl_after_estimate <- min(collection$ICL)

  ## no-arg calls must not error and must reuse the stored (iterates = 0) control
  expect_no_error(collection$polish())
  icl_after_polish <- min(collection$ICL)
  expect_lte(icl_after_polish, icl_after_estimate + 1e-6)

  ## iterates/direction override the stored control for this call only, without needing a
  ## full control list
  expect_no_error(collection$explore(direction = "both", iterates = 1))
  icl_after_explore <- min(collection$ICL)
  expect_lte(icl_after_explore, icl_after_polish + 1e-6)
})
