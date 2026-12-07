context("test-consistency-on-fully-observed-network")

library(igraph)

test_that("SimpleSBM_fit_missSBM and missSBMfit are coherent", {
  data("war")

  ## adjacency matrix without missing values
  A <- war$belligerent %>%  igraph::as_adjacency_matrix()

  ## coherence of partlyObservedNetwork object
  partlyObservedNet <- missSBM:::partlyObservedNetwork$new(A)
  expect_equal(ncol(A), partlyObservedNet$nbNodes)
  expect_equal(ncol(A) * (ncol(A) - 1)/2, partlyObservedNet$nbDyads)
  expect_equal(rep(TRUE, ncol(A)), partlyObservedNet$observedNodes)

  ## initial clustering
  Q <- 3
  cl0   <- partlyObservedNet$clustering(Q)[[1]]

  control <- list(threshold = 1e-4, maxIter = 200, fixPointIter = 5, trace = FALSE)

  ## using SBM_fit class
  my_SBM <- missSBM:::SimpleSBM_fit_noCov$new(partlyObservedNet, clusterInit = cl0)
  my_SBM$doVEM(control$threshold, control$maxIter, control$fixPointIter, control$trace)
  my_SBM$ICL

  ## using missSBM_fit class
  my_missSBM <- missSBM:::new_missSBM_fit(partlyObservedNet, netSampling = "node", clusterInit = cl0)
  my_missSBM$doVEM(control)
  my_missSBM$fittedSBM$ICL

  ## using missSBM_collection class
  my_collection <- missSBM_collection$new(
      partlyObservedNet  = partlyObservedNet,
      sampling    = "node",
      clusterInit = list(cl0),
      control = list(trace = FALSE, useCov = TRUE)
  )
  my_collection$estimate(control)

  ## the same ICL (at the MAP memberships), but for the parameter of the sampling (every node is
  ## observed: its expected log-likelihood is 0)
  ## (the two fits start from the same clustering and run the same VEM)
  expect_equal(my_missSBM$ICL, my_missSBM$fittedSBM$ICL + log(ncol(A)))
  expect_equal(my_missSBM$ICL, my_SBM$ICL + log(ncol(A)), tolerance = 1e-6)

  ## the collection runs the same VEM, then repair(): a fit whose VEM emptied a class is refitted
  ## from a repaired clustering (moving a node drawn at random). Whether the VEM empties a class
  ## depends on the platform here: the graph of the second-order paths of this network has several
  ## connected components, so the leading eigenvalue of the spectral clustering is multiple and
  ## the initial clustering depends on the rounding errors of the eigensolver.
  if (missSBM:::is_degenerate(my_missSBM)) {
    expect_false(missSBM:::is_degenerate(my_collection$models[[1]]))
    expect_lt(unname(my_collection$ICL), my_missSBM$ICL)
  } else {
    expect_equal(unname(my_collection$ICL), my_SBM$ICL + log(ncol(A)), tolerance = 1e-6)
  }
})
