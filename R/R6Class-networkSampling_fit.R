## the log-likelihood of Bernoulli rates p (a scalar, or a vector or a matrix of rates) given the
## numbers of observed and of missing units n_o and n_m (expected numbers, or 0/1 indicators),
## with 0 log 0 = 0: a rate of 0 (resp. 1) has no observed (resp. missing) unit
.loglik_rates <- function(n_o, n_m, p) {
  sum(n_o * log(p + (p == 0))) + sum(n_m * log(1 - p + (p == 1)))
}

## for each node i and block q, the term of a Q x Q matrix L over the dyads of the pattern M
## (M_ij != 0) where i is either end: sum_j sum_l (M_ij Z_jl L_ql + M_ji Z_jl L_lq), computed
## without transposing M
.dyad_block_term <- function(M, Z, L) {
  as.matrix(M %*% Z %*% t(L) + Matrix::crossprod(M, Z) %*% L)
}

#' Virtual class of the fits of a sampling design
#'
#' The mother of [`networkSamplingDyads_fit`] and [`networkSamplingNodes_fit`], with the defaults
#' of a sampling that does not depend on the blocks: no parameter indexed by the blocks, nothing
#' to update along the VEM, no term in the update of the blocks. Each design defines
#' \code{vExpec_at(Z)}, the expected log-likelihood of the sampling at memberships Z (which it
#' ignores if it does not depend on the blocks); \code{vExpec} is its value at the memberships of
#' the last update of the parameters.
#' @include R6Class-networkSampling.R
#' @import R6
networkSampling_fit <-
  R6::R6Class(classname = "networkSampling_fit",
  inherit = networkSampling,
  private = list(
    card   = NULL, # number of sampling units (dyads or nodes), counted by the penalty
    card_o = NULL, # number of observed units
    card_m = NULL, # number of missing units
    Z      = NULL, # memberships of the last update of the parameters (designs depending on the blocks)
    y      = NULL, # 0/1 indicator of the observed units (designs with covariates)
    ## logistic regression of the observation of the units on the covariates X (with the intercept)
    fit_logistic = function(X, y) {
      glm_out     <- suppressWarnings(glm.fit(X, y, family = binomial()))
      private$psi <- coefficients(glm_out)
      private$rho <- fitted(glm_out)
      private$y   <- y
    }
  ),
  public = list(
    #' @description show method
    show = function() {
      super$show()
      cat("  $penalty, $vExpec\n")
    },
    #' @description update the parameters along the VEM: nothing to do by default, the
    #'   parameters of a sampling not depending on the blocks being estimated once
    #' @param ... use for compatibility
    update_parameters = function(...) {invisible(NULL)},
    #' @description permute the parameters indexed by the blocks, after the blocks of the SBM
    #'   were permuted. By default, nothing to do (no parameter indexed by the blocks)
    #' @param o the permutation applied to the blocks (new block k is former block \code{o[k]})
    reorder = function(o) {invisible(self)},
    #' @description the variational expectation of the log-likelihood of the sampling at given
    #'   memberships (used by the ICL, at the MAP memberships), defined by each design
    #' @param Z an n x Q matrix of memberships
    vExpec_at = function(Z) {stop("vExpec_at() is defined by each sampling design")},
    #' @description the term of the sampling in the update of the blocks (log lambda): for each
    #'   node i and block q, the expected log-likelihood of the sampling terms involving i if it
    #'   were in block q, the other nodes following the memberships Z. 0 when the sampling does
    #'   not depend on the blocks
    #' @param Z an n x Q matrix of memberships
    log_lambda = function(Z) {0}
  ),
  active = list(
    #' @field penalty double, value of the penalty term in ICL: the parameters of the sampling
    #'   count all the sampling units (dyads or nodes), the sampling matrix being fully observed
    penalty = function(value) {log(private$card) * self$df},
    #' @field vExpec variational expectation of the log-likelihood of the sampling, at the
    #'   memberships of the last update of the parameters
    vExpec = function(value) {self$vExpec_at(private$Z)}
  )
)

#' Virtual class of the fits of the sampling designs on the dyads
#' @import R6
networkSamplingDyads_fit <-
  R6::R6Class(classname = "networkSamplingDyads_fit",
  inherit = networkSampling_fit,
  public = list(
    #' @description constructor
    #' @param partlyObservedNetwork a object with class partlyObservedNetwork representing the observed data with possibly missing entries
    #' @param name a character for the name of sampling to fit on the partlyObservedNetwork
    initialize = function(partlyObservedNetwork, name) {
      private$name   <- name
      private$card   <- partlyObservedNetwork$nbDyads
      private$card_o <- sum(partlyObservedNetwork$samplingMatrix)
      private$card_m <- private$card - private$card_o
    }
  )
)

#' Virtual class of the fits of the sampling designs on the nodes
#' @import R6
networkSamplingNodes_fit <-
  R6::R6Class(classname = "networkSamplingNodes_fit",
  inherit = networkSampling_fit,
  private = list(
    N_obs = NULL  # boolean for observed nodes
  ),
  public = list(
    #' @description constructor
    #' @param partlyObservedNetwork a object with class partlyObservedNetwork representing the observed data with possibly missing entries
    #' @param name a character for the name of sampling to fit on the partlyObservedNetwork
    initialize = function(partlyObservedNetwork, name) {
      private$name   <- name
      private$N_obs  <- partlyObservedNetwork$observedNodes
      private$card   <- partlyObservedNetwork$nbNodes
      private$card_o <- sum(partlyObservedNetwork$observedNodes)
      private$card_m <- private$card - private$card_o
    }
  )
)

#' Class for fitting a dyad sampling
dyadSampling_fit <-
  R6::R6Class(classname = "dyadSampling_fit",
  inherit = networkSamplingDyads_fit,
  public = list(
    #' @description constructor
    #' @param ... used for compatibility
    initialize = function(partlyObservedNetwork, ...) {
      super$initialize(partlyObservedNetwork, "dyad")
      private$psi <- check_boundaries(private$card_o / private$card)
    },
    #' @description the variational expectation of the log-likelihood of the sampling
    #' @param Z not used: the sampling does not depend on the blocks
    vExpec_at = function(Z = NULL) {.loglik_rates(private$card_o, private$card_m, private$psi)}
  )
)

#' Class for fitting a dyad sampling with covariates
covarDyadSampling_fit <-
  R6::R6Class(classname = "covarDyadSampling_fit",
  inherit = networkSamplingDyads_fit,
  public = list(
    #' @description constructor
    #' @param ... used for compatibility
    initialize = function(partlyObservedNetwork, ...) {
      super$initialize(partlyObservedNetwork, "covar-dyad")
      dyads <- which(valid_dyads(dim(partlyObservedNetwork$networkData), partlyObservedNetwork$is_directed), arr.ind = TRUE)
      X <- cbind(1, apply(partlyObservedNetwork$covarArray, 3, function(x) x[dyads]))
      private$fit_logistic(X, partlyObservedNetwork$samplingMatrix[dyads])
    },
    #' @description the variational expectation of the log-likelihood of the sampling
    #' @param Z not used: the sampling does not depend on the blocks
    vExpec_at = function(Z = NULL) {.loglik_rates(private$y, 1 - private$y, private$rho)}
  )
)

#' Class for fitting a node sampling
nodeSampling_fit <-
  R6::R6Class(classname = "nodeSampling_fit",
  inherit = networkSamplingNodes_fit,
  public = list(
    #' @description constructor
    #' @param ... used for compatibility
    initialize = function(partlyObservedNetwork, ...) {
      super$initialize(partlyObservedNetwork, "node")
      private$psi <- private$card_o / private$card
    },
    #' @description the variational expectation of the log-likelihood of the sampling
    #' @param Z not used: the sampling does not depend on the blocks
    vExpec_at = function(Z = NULL) {.loglik_rates(private$card_o, private$card_m, private$psi)}
  )
)

#' Class for fitting a node-centered sampling with covariate
covarNodeSampling_fit <-
  R6::R6Class(classname = "covarNodeSampling_fit",
  inherit = networkSamplingNodes_fit,
  public = list(
    #' @description constructor
    #' @param ... used for compatibility
    initialize = function(partlyObservedNetwork, ...) {
      super$initialize(partlyObservedNetwork, "covar-node")
      private$fit_logistic(cbind(1, partlyObservedNetwork$covarMatrix), 1 * (partlyObservedNetwork$observedNodes))
    },
    #' @description the variational expectation of the log-likelihood of the sampling
    #' @param Z not used: the sampling does not depend on the blocks
    vExpec_at = function(Z = NULL) {.loglik_rates(private$y, 1 - private$y, private$rho)}
  )
)

#' Class for fitting a double-standard sampling
#'
#' A dyad is observed with probability \eqn{p_0} if it is 0, \eqn{p_1} if it is 1 (the vector of
#' parameters is \eqn{(p_0, p_1)}). Given the blocks, a dyad between blocks q and l is missing
#' with probability \eqn{m_{ql} = \pi_{ql}(1 - p_1) + (1 - \pi_{ql})(1 - p_0)}: the missing dyads
#' are integrated out given the blocks, and the posterior probability that a missing dyad between
#' blocks q and l is an edge is \eqn{\nu_{ql} = \pi_{ql}(1 - p_1) / m_{ql}}, a Q x Q matrix.
#' The parameters are updated jointly with the connectivity of the SBM (see
#' [SimpleSBM_fit_doubleStandard]): this class only stores them, with the terms of the sampling.
#'
#' With a single block, \eqn{(\pi, p_0, p_1)} are not identifiable: the observed data only inform
#' \eqn{\pi p_1} and \eqn{(1 - \pi) p_0}. The fit is then constrained to \eqn{p_0 = p_1}, that is,
#' to dyad sampling, with one parameter.
doubleStandardSampling_fit <-
  R6::R6Class(classname = "doubleStandardSampling_fit",
  inherit = networkSamplingDyads_fit,
  private = list(
    So     = NULL, ## number of observed edges
    So.bar = NULL, ## number of observed non-edges
    S      = NULL, ## pattern of the missing dyads (upper triangle if undirected)
    theta  = NULL, ## connectivity of the SBM at the last update of the parameters
    ## probability that a dyad between blocks q and l is missing
    m      = function() private$theta * (1 - private$psi[2]) + (1 - private$theta) * (1 - private$psi[1]),
    ## posterior probability that a missing dyad between blocks q and l is an edge
    nu     = function() check_boundaries(private$theta * (1 - private$psi[2]) / private$m()),
    single_block = function() ncol(private$Z) == 1
  ),
  public = list(
    #' @description constructor
    #' @param blockInit n x Q matrix of initial block indicators
    #' @param connectInit Q x Q matrix of initial connectivity of the SBM
    initialize = function(partlyObservedNetwork, blockInit, connectInit) {
      super$initialize(partlyObservedNetwork, "double-standard")
      private$So     <- sum(partlyObservedNetwork$networkData)
      private$So.bar <- private$card_o - private$So
      private$S      <- partlyObservedNetwork$samplingMatrixBar
      ## starts from dyad sampling, p0 = p1
      private$psi    <- rep(private$card_o / private$card, 2)
      private$Z      <- blockInit
      private$theta  <- connectInit
    },
    #' @description stores the parameters, updated jointly with the connectivity of the SBM
    #'   (see [SimpleSBM_fit_doubleStandard]), and the current blocks
    #' @param Z probabilities of block memberships
    #' @param theta the connectivity of the SBM
    #' @param psi the updated (p0, p1); \code{NULL} with a single block, where p0 = p1 is the
    #'   observation rate (dyad sampling)
    #' @param ... use for compatibility
    update_parameters = function(Z, theta, psi = NULL, ...) {
      private$Z     <- Z
      private$theta <- theta
      private$psi <- if (private$single_block() || is.null(psi))
        rep(private$card_o / private$card, 2) else psi
      invisible(self)
    },
    #' @description permute the parameters indexed by the blocks, after the blocks of the SBM
    #'   were permuted
    #' @param o the permutation applied to the blocks (new block k is former block \code{o[k]})
    reorder = function(o) {
      private$Z     <- private$Z[, o, drop = FALSE]
      private$theta <- private$theta[o, o, drop = FALSE]
      invisible(self)
    },
    #' @description the variational expectation of the log-likelihood of the sampling at given
    #'   memberships, the missing dyads being integrated out given the blocks:
    #'   \eqn{E_\tau[\log p(R \mid Y^o, Z)]}
    #' @param Z an n x Q matrix of memberships
    vExpec_at = function(Z) {
      log(private$psi[2]) * private$So + log(private$psi[1]) * private$So.bar +
        sum(.block_counts(Z, private$S) * log(private$m()))
    },
    #' @description the term of the missing dyads in the update of the blocks: for each node i
    #'   and block q, \eqn{\sum_j \sum_l Z_{jl} \log m_{ql}} over the missing dyads (i, j) (the
    #'   observed dyads give a term that does not depend on the blocks)
    #' @param Z an n x Q matrix of memberships
    log_lambda = function(Z) {.dyad_block_term(private$S, Z, log(private$m()))}
  ),
  active = list(
    #' @field df the number of parameters: 2, or 1 with a single block (p0 = p1)
    df = function(value) {if (private$single_block()) 1 else 2},
    #' @field blockImputation Q x Q matrix, the posterior probability that a missing dyad between
    #'   blocks q and l is an edge, with the current parameters
    blockImputation = function(value) {private$nu()}
  )
)

#' Class for fitting a block-dyad sampling
blockDyadSampling_fit <-
  R6::R6Class(classname = "blockDyadSampling_fit",
  inherit  = networkSamplingDyads_fit,
  private  = list(
    R        = NULL,  ## sampling matrix
    S        = NULL,
    directed = NULL
  ),
  public = list(
    #' @description constructor
    #' @param blockInit n x Q matrix of initial block indicators
    initialize = function(partlyObservedNetwork, blockInit) {
      super$initialize(partlyObservedNetwork, "block-dyad")
      private$R <- partlyObservedNetwork$samplingMatrix
      private$S <- partlyObservedNetwork$samplingMatrixBar
      private$directed <- partlyObservedNetwork$is_directed
      self$update_parameters(blockInit)
    },
    #' @description update the parameters: the observation rate of the dyads between each pair
    #'   of blocks, \eqn{\hat\psi_{q\ell} = (Z^\top R Z)_{q\ell} / (Z^\top (R + \bar R) Z)_{q\ell}},
    #'   symmetrized in an undirected network (where R and \eqn{\bar R} only hold the upper
    #'   triangle)
    #' @param Z probabilities of block memberships
    #' @param ... use for compatibility
    update_parameters = function(Z, ...) {
      private$Z <- Z
      N_o <- .block_counts(Z, private$R) # expected observed dyads between blocks q and l
      N_m <- .block_counts(Z, private$S) # expected missing dyads
      if (!private$directed) {N_o <- N_o + t(N_o); N_m <- N_m + t(N_m)}
      private$psi <- check_boundaries(N_o / (N_o + N_m))
    },
    #' @description permute the parameters indexed by the blocks, after the blocks of the SBM
    #'   were permuted
    #' @param o the permutation applied to the blocks (new block k is former block \code{o[k]})
    reorder = function(o) {
      private$psi <- private$psi[o, o, drop = FALSE]
      private$Z   <- private$Z[, o, drop = FALSE]
      invisible(self)
    },
    #' @description the variational expectation of the log-likelihood of the sampling at given
    #'   memberships: the expectation of the log (not the log of the expectation), consistent
    #'   with the update of psi and with log_lambda, computed through \eqn{Z^\top R Z} and
    #'   \eqn{Z^\top \bar R Z}, without any n x n matrix
    #' @param Z an n x Q matrix of memberships
    vExpec_at = function(Z) {
      .loglik_rates(.block_counts(Z, private$R), .block_counts(Z, private$S), private$psi)
    },
    #' @description the term of the sampling in the update of the blocks: for each node i and
    #'   block q, \eqn{\sum_j \sum_l Z_{jl} \log \psi_{ql}} over its observed dyads (i, j), plus
    #'   the same with \eqn{\log(1 - \psi_{ql})} over its missing dyads
    #' @param Z an n x Q matrix of memberships
    log_lambda = function(Z) {
      .dyad_block_term(private$R, Z, log(private$psi)) + .dyad_block_term(private$S, Z, log(1 - private$psi))
    }
  ),
  active = list(
    #' @field df the number of parameters: \eqn{Q^2}, or \eqn{Q(Q+1)/2} in an undirected network
    #'   (\eqn{\psi} is symmetric)
    df = function(value) {
      Q <- ncol(private$psi)
      if (private$directed) Q^2 else Q * (Q + 1) / 2
    }
  )
)

#' Class for fitting a block-node sampling
blockNodeSampling_fit <-
  R6::R6Class(classname = "blockNodeSampling_fit",
  inherit = networkSamplingNodes_fit,
  public = list(
    #' @description constructor
    #' @param blockInit n x Q matrix of initial block indicators
    initialize = function(partlyObservedNetwork, blockInit) {
      super$initialize(partlyObservedNetwork, "block-node")
      self$update_parameters(blockInit)
    },
    #' @description update the parameters: the observation rate of the nodes of each block
    #' @param Z probabilities of block memberships
    #' @param ... use for compatibility
    update_parameters = function(Z, ...) {
      private$Z   <- Z
      So <- colSums(Z[ private$N_obs, , drop = FALSE]) # expected observed nodes in each block
      Sm <- colSums(Z[!private$N_obs, , drop = FALSE]) # expected missing nodes
      private$psi <- check_boundaries(So / (So + Sm))
    },
    #' @description permute the parameters indexed by the blocks, after the blocks of the SBM
    #'   were permuted
    #' @param o the permutation applied to the blocks (new block k is former block \code{o[k]})
    reorder = function(o) {
      private$psi <- private$psi[o]
      private$Z   <- private$Z[, o, drop = FALSE]
      invisible(self)
    },
    #' @description the variational expectation of the log-likelihood of the sampling at given
    #'   memberships (used by the ICL, at the MAP memberships)
    #' @param Z an n x Q matrix of memberships
    vExpec_at = function(Z) {
      .loglik_rates(colSums(Z[private$N_obs, , drop = FALSE]), colSums(Z[!private$N_obs, , drop = FALSE]), private$psi)
    },
    #' @description the term of the sampling in the update of the blocks: \eqn{\log \psi_q} for
    #'   an observed node, \eqn{\log(1 - \psi_q)} for a missing one
    #' @param Z not used: the sampling of a node only depends on its own block
    log_lambda = function(Z = NULL) {
      sapply(private$psi, function(psi) ifelse(private$N_obs, log(psi), log(1 - psi)))
    }
  )
)

#' Class for fitting a degree sampling
degreeSampling_fit <-
  R6::R6Class(classname = "degreeSampling_fit",
  inherit = networkSamplingNodes_fit,
  ## Everything is stored in O(n + number of missing dyads): the degrees as vectors, the
  ## imputations on the sparse pattern of the missing dyads (upper triangle if undirected).
  private = list(
    directed = NULL,
    D_obs = NULL, # degrees on the observed part of the network (constant)
    miss_i = NULL, miss_j = NULL, # row and column of each missing dyad, in the order of the pattern
    miss_t = NULL, # directed: position of dyad (j, i) among the missing dyads, NA if it is observed
    nu_x = NULL, # current imputations of the missing dyads, in the order of the pattern
    ksi = NULL, # additional variational parameter for approximation in the logistic function
    D   = NULL, # expected degrees: observed part + imputations of the missing dyads
    D2  = NULL  # expected squared degrees
  ),
  public = list(
    #' @description constructor
    #' @param blockInit n x Q matrix of initial block indicators
    #' @param connectInit Q x Q matrix of initial block probabilities of connection
    initialize = function(partlyObservedNetwork, blockInit, connectInit) {
      super$initialize(partlyObservedNetwork, "degree")

      private$directed <- partlyObservedNetwork$is_directed
      S <- partlyObservedNetwork$samplingMatrixBar
      private$miss_i <- S@i + 1L
      private$miss_j <- rep.int(seq_len(ncol(S)), diff(S@p))
      if (private$directed) {
        n <- ncol(S)
        key <- private$miss_i + (private$miss_j - 1) * n
        private$miss_t <- match(private$miss_j + (private$miss_i - 1) * n, key)
      }
      Y <- partlyObservedNetwork$networkData
      private$D_obs <- as.numeric(
        if (private$directed) Matrix::rowSums(Y) else Matrix::rowSums(Y) + Matrix::colSums(Y)
      )
      ## degrees on the observed part, to initialize psi
      private$D <- private$D_obs

      ## will fluctuate along the algorithm
      private$psi <- coefficients(glm(1*(private$N_obs) ~ private$D, family = binomial(link = "logit")))

      self$update_parameters(.bilinear_at_pattern(blockInit, connectInit, S))
    },
    #' @description update the parameters given the imputations: the expected degrees, the
    #'   parameters zeta of the bound of Jaakkola and Jordan, then (a, b)
    #' @param nu the imputations of the missing dyads (sparse matrix with the pattern of the missing dyads)
    #' @param ... used for compatibility
    update_parameters = function(nu, ...) {
      ## bound of Jaakkola and Jordan on the logistic model logit(psi[1] + psi[2] * degree): zeta
      ## is the parameter of the bound of each node, h(zeta) its quadratic coefficient, and (a, b)
      ## solve the resulting 2 x 2 weighted least-squares system (Tabouy, Barbillon & Chiquet, 2019)
      private$nu_x <- nu@x
      ## expected degrees and their second moments: sums over the rows (and the columns, for the
      ## other triangle of an undirected network) of the imputations
      row_sums <- function(M) {
        as.numeric(if (private$directed) Matrix::rowSums(M) else Matrix::rowSums(M) + Matrix::colSums(M))
      }
      private$D <- private$D_obs + row_sums(nu)
      V <- nu
      V@x <- nu@x * (1 - nu@x)
      D2 <- row_sums(V) + private$D^2
      private$D2 <- D2
      ## the optimal zeta_i = sqrt(E[(a + b D_i)^2]), any positive value (not a probability: it is
      ## often above 1); bounded away from 0, where h(zeta) is 0/0
      private$ksi <- pmax(sqrt(pmax(private$psi[1]^2 + private$psi[2]^2 * D2 + 2 * private$psi[1] * private$psi[2] * private$D, 0)), 1e-6)
      C  <- .5 * length(private$D) - sum(!private$N_obs)
      s1 <- .5 * sum(private$D) - sum(private$D[!private$N_obs])
      s_hksi   <- sum(h(private$ksi))
      s_hksiD  <- sum(h(private$ksi) * private$D)
      s_hksiD2 <- sum(h(private$ksi) * D2)
      denom <- 2 * (s_hksi * s_hksiD2 - s_hksiD^2)
      a <- (s1 * s_hksiD - C * s_hksiD2) / denom
      b <- (C * s_hksiD - s1 * s_hksi) / denom
      private$psi <- c(a, b)
    },
    #' @description a method to update the imputation of the missing entries.
    #' @param PI the matrix of inter/intra class probability of connection
    #' @param ... use for compatibility
    update_imputation = function(PI,...) {
      ## for a missing dyad (i, j): C_ij + C_ji - psi[2], with
      ## C_ij = 2 h(ksi_i) (psi[1] psi[2] + psi[2]^2 (1 + D_i - nu_ij)), nu_ij taken as 0 when the
      ## dyad is observed (only possible for (j, i) in a directed network)
      ## in one pass over the missing dyads, in C++
      nu  <- PI
      nu@x <- degree_imputation_cpp(PI@x, private$miss_i, private$miss_j, private$nu_x,
                                    if (private$directed) private$miss_t else integer(0),
                                    2 * h(private$ksi), private$D, private$psi[1], private$psi[2],
                                    private$directed)
      nu
    },
    #' @description lower bound of the variational expectation of the log-likelihood of the
    #'   sampling, by the bound of Jaakkola and Jordan: with x_i = a + b D_i,
    #'   \eqn{\log \sigma(x) \geq \log \sigma(\zeta) + (x - \zeta)/2 + h(\zeta)(x^2 - \zeta^2)}
    #'   and \eqn{\log(1 - \sigma(x)) = \log \sigma(x) - x}, in expectation over the imputations
    #' @param Z not used: the sampling depends on the imputations, not on the blocks
    vExpec_at = function(Z = NULL) {
      a <- private$psi[1]; b <- private$psi[2]; z <- private$ksi; D <- private$D
      - sum((a + b * D)[!private$N_obs]) +
        sum(-log1p(exp(-z)) + (a + b * D - z) / 2 + h(z) * (a^2 + 2 * a * b * D + b^2 * private$D2 - z^2))
    }
  )
)
