context("the class of the fit of each design")

set.seed(1)
sbm_sim <- sbm::sampleSimpleSBM(60, c(.5, .5), list(mean = matrix(c(.5, .1, .1, .4), 2, 2)))
params <- list("dyad" = .7, "node" = .7, "block-node" = c(.8, .5), "block-dyad" = matrix(c(.8, .5, .5, .7), 2, 2),
               "double-standard" = c(.4, .8), "degree" = c(-1, .1), "snowball" = c(2, .2))
expected <- c("dyad" = "missSBM_fit", "node" = "missSBM_fit", "block-node" = "missSBM_fit",
              "block-dyad" = "missSBM_fit", "snowball" = "missSBM_fit",
              "double-standard" = "missSBM_fit_doubleStandard", "degree" = "missSBM_fit_degree")

test_that("new_missSBM_fit() builds the class of each design, all inheriting from missSBM_fit", {
  for (sampling in names(params)) {
    set.seed(2)
    A   <- suppressWarnings(observeNetwork(sbm_sim$networkData, sampling, params[[sampling]], clusters = sbm_sim$memberships))
    pon <- partlyObservedNetwork$new(A)
    fit <- new_missSBM_fit(pon, sampling, sbm_sim$memberships)
    expect_equal(class(fit)[1], expected[[sampling]])
    expect_true(inherits(fit, "missSBM_fit"))
    fit$doVEM(list(threshold = 1e-2, maxIter = 20, fixPointIter = 2, trace = FALSE))
    ## the imputations are variational parameters for 'degree' only
    if (sampling == "degree") expect_s4_class(fit$imputations, "dgCMatrix") else expect_null(fit$imputations)
    expect_equal(fit$entropyImputed == 0, sampling != "degree")
    ## the candidates of split() and merge() keep the class of the fit
    expect_equal(class(fit$merge(c(1, 2)))[1], expected[[sampling]])
  }
})

test_that("the base class refuses the designs of its subclasses", {
  A   <- suppressWarnings(observeNetwork(sbm_sim$networkData, "degree", c(-1, .1)))
  pon <- partlyObservedNetwork$new(A)
  expect_error(missSBM_fit$new(pon, "degree", sbm_sim$memberships), "missSBM_fit_degree")
  expect_error(missSBM_fit$new(pon, "double-standard", sbm_sim$memberships), "missSBM_fit_doubleStandard")
  expect_error(missSBM_fit_degree$new(pon, "dyad", sbm_sim$memberships), "missSBM_fit")
})
