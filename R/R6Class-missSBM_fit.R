## roxygen2 doc fragments reused via inline `r` expressions across this class's methods, avoiding
## many near-duplicate @param lines (@template is superseded, see
## https://roxygen2.r-lib.org/articles/reuse.html)
.rd_control_vem <- "a list of VEM control parameters (see [estimateMissSBM()])"
.rd_trial_niter <- "number of VEM iterations used for the trial fits. Default is 2."

#' An R6 class to represent an SBM fit with missing data
#'
#' @description The function [estimateMissSBM()] fits a collection of SBM for varying number of block.
#' Each fitted SBM is an instance of an R6 object with class [`missSBM_fit`], described here.
#'
#' This class implements the designs whose missing dyads are integrated out given the blocks
#' ("dyad", "node", "covar-dyad", "covar-node", "block-node", "block-dyad", "snowball"). The two
#' other designs have their own classes, inheriting from it: [`missSBM_fit_doubleStandard`]
#' (missing dyads integrated out too, with a joint update of the connectivity and of the sampling
#' parameters) and [`missSBM_fit_degree`] (missing dyads that cannot be integrated out, imputed by
#' variational parameters). Use [new_missSBM_fit()] to build the fit of any design.
#'
#' Fields are accessed via active binding and cannot be changed by the user.
#'
#' This class comes with a set of R6 methods, some of them being useful for the user and exported
#' as S3 methods. See the documentation for  [show()], [print()], [fitted()], [predict()], [plot()].
#'
#' @examples
#' ## Sample 75% of dyads in  French political Blogosphere's network data
#' adjMatrix <- missSBM::frenchblog2007 %>%
#'   igraph::as_adjacency_matrix(sparse = FALSE) %>%
#'   missSBM::observeNetwork(sampling = "dyad", parameters = 0.75)
#' collection <- estimateMissSBM(adjMatrix, 3:5, sampling = "dyad")
#' my_missSBM_fit <- collection$bestModel
#' class(my_missSBM_fit)
#' plot(my_missSBM_fit, "imputed")
#'
#' @include R6Class-simpleSBM_fit.R
#' @include R6Class-networkSampling_fit.R
#' @export
missSBM_fit <-
  R6::R6Class(classname = "missSBM_fit",
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PRIVATE MEMBERS
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## fields for internal use (referring to mathematical notations)
  private = list(
    sampling   = NULL, # fit of the current sampling model (object of class 'networkSampling_fit')
    SBM        = NULL, # fit of the current stochastic block model (object of class 'SBM_fit')
    optStatus  = NULL, # status of the optimization process
    ## the designs fitted by the class
    designs    = c("dyad", "node", "covar-dyad", "covar-node", "block-node", "block-dyad", "snowball"),

    ## kept so split()/merge() can build a sibling fit with one more/fewer block
    partlyObservedNet = NULL,
    netSampling       = NULL,
    useCov            = NULL,

    ## the SBM and the sampling fits of the design (overridden by the subclasses)
    make_SBM = function(partlyObservedNet, clusterInit, covariates) {
      ## the SBM part is fitted on the observed dyads: the missing dyads are integrated out given
      ## the blocks, and the sampling only adds its term to the update of the blocks
      if (length(covariates) == 0) SimpleSBM_fit_noCov$new(partlyObservedNet, clusterInit)
      else SimpleSBM_fit_withCov$new(partlyObservedNet, clusterInit, covariates)
    },
    make_sampling = function(partlyObservedNet, netSampling, clusterInit) {
      switch(netSampling,
        "dyad"       = dyadSampling_fit$new(partlyObservedNet),
        "node"       = nodeSampling_fit$new(partlyObservedNet),
        "covar-dyad" = covarDyadSampling_fit$new(partlyObservedNet),
        "covar-node" = covarNodeSampling_fit$new(partlyObservedNet),
        "block-node" = blockNodeSampling_fit$new(partlyObservedNet, clustering_indicator(clusterInit)),
        "block-dyad" = blockDyadSampling_fit$new(partlyObservedNet, clustering_indicator(clusterInit)),
        "snowball"   = nodeSampling_fit$new(partlyObservedNet) # estimated sampling parameter not relevant
      )
    },

    ## the VEM, with no imputation of the missing dyads along it, as they are integrated out
    ## given the blocks (overridden by 'degree', which needs them)
    vem = function(control) {
      run_VEM(
        control    = control,
        init_stop  = FALSE,
        e_step     = function(fixPointIter) {
          for (i in seq.int(fixPointIter)) {
            # update the variational parameters for block memberships (a.k.a tau)
            private$SBM$update_blocks(log_lambda = private$sampling$log_lambda(private$SBM$probMemberships))
          }
        },
        m_step     = function() private$m_step(),
        get_loglik = function() self$loglik,
        get_theta  = function() private$SBM$connectParam$mean,
        snapshot   = private$snapshot,
        restore    = private$restore,
        ## the parameters of the sampling indexed by the blocks follow the permutation
        reorder    = function() private$sampling$reorder(private$SBM$reorder())
      )
    },
    m_step = function() {
      # update the parameters of the SBM (a.k.a pi and theta), on the observed dyads
      private$SBM$update_parameters()
      # update the parameters of network sampling process (a.k.a psi)
      private$sampling$update_parameters(Z = private$SBM$probMemberships)
    },

    ## the imputations of the missing dyads: those of the SBM, computed on demand
    imputed_values = function() private$SBM$imputation,
    ## the terms of the missing dyads in the bound, at the memberships Z (the current ones by
    ## default), and the entropy of their variational distribution: none when they are
    ## integrated out (overridden by 'degree')
    vExpec_missing  = function(Z = NULL) 0,
    entropy_missing = function() 0,

    ## replaces self's fit by that of a candidate (polish(), repair(), split(), merge())
    adopt = function(candidate) {
      private$SBM      <- candidate$fittedSBM
      private$sampling <- candidate$fittedSampling
    },

    ## a lightweight snapshot of the fit along the VEM (no cloning of the network data), and its
    ## restoration
    snapshot = function() {
      list(SBM = private$SBM$get_state(), sampling = private$sampling$clone())
    },
    restore = function(state) {
      private$SBM$set_state(state$SBM)
      private$sampling <- state$sampling
    },

    ## builds a new missSBM_fit from a candidate clustering, either replacing self's own fit
    ## (in_place = TRUE) or returning it as a new object -- shared by split() and merge()
    build_candidate = function(candidate_labels, in_place) {
      new_fit <- new_missSBM_fit(private$partlyObservedNet, private$netSampling, candidate_labels, private$useCov)
      if (in_place) {
        private$adopt(new_fit) # not fitted yet
        return(invisible(self))
      }
      new_fit
    },

    ## shared by candidates_split()/candidates_merge(): builds make_candidate(item) for each
    ## item in items, trial-fits it (maxIter capped to trial_niter, tracing off), in parallel,
    ## then discards any candidate that came out degenerate
    trial_fit_candidates = function(items, make_candidate, control, trial_niter) {
      control_fast <- control
      control_fast$maxIter <- trial_niter
      control_fast$trace   <- FALSE

      candidates <- future_lapply_shuffled(items, function(item) {
        candidate <- make_candidate(item)
        candidate$doVEM(control_fast)
        candidate
      })
      Filter(function(m) !is_degenerate(m), candidates)
    }
  ),
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PUBLIC MEMBERS
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  public = list(
    #' @description constructor for networkSampling
    #' @param partlyObservedNet An object with class [`partlyObservedNetwork`].
    #' @param netSampling The sampling design for the modelling of missing data (see
    #'   [estimateMissSBM()]), one of the designs of the class: "double-standard" for
    #'   [`missSBM_fit_doubleStandard`], "degree" for [`missSBM_fit_degree`], the others for
    #'   [`missSBM_fit`] (see [new_missSBM_fit()])
    #' @param clusterInit Initial clustering: a vector with size \code{ncol(adjacencyMatrix)}, providing a user-defined clustering. The number of blocks is deduced from the number of levels in with \code{clusterInit}.
    #' @param useCov logical. If covariates are present in partlyObservedNet, should they be used for the inference or of the network sampling design, or just for the SBM inference? default is TRUE.
    initialize = function(partlyObservedNet, netSampling, clusterInit, useCov = TRUE) {

      ## Basic sanity checks
      stopifnot(netSampling %in% available_samplings)
      stopifnot(inherits(partlyObservedNet, "partlyObservedNetwork"))
      stopifnot(is.numeric(clusterInit))
      if (!(netSampling %in% private$designs))
        stop("the design '", netSampling, "' is fitted by the class ", class_missSBM_fit(netSampling),
             ": use new_missSBM_fit()", call. = FALSE)

      covariates <- array2list(partlyObservedNet$covarArray)
      if (!useCov) covariates <- list()
      private$SBM      <- private$make_SBM(partlyObservedNet, clusterInit, covariates)
      private$sampling <- private$make_sampling(partlyObservedNet, netSampling, clusterInit)

      private$partlyObservedNet <- partlyObservedNet
      private$netSampling       <- netSampling
      private$useCov            <- useCov
    },
    #' @description a method to perform inference of the current missSBM fit with variational EM
    #' @param control `r .rd_control_vem`
    doVEM = function(control = list(threshold = 1e-2, maxIter = 100, fixPointIter = 3, trace = TRUE)) {

      ## Starting the Variational EM algorithm
      if (control$trace) cat("\n Adjusting Variational EM for Stochastic Block Model\n")
      if (control$trace) cat("\n\tDyads are distributed according to a '",
                             ifelse(private$SBM$directed, "directed", "undirected"),"' SBM.\n", sep = "")
      if (control$trace) cat("\n\tImputation assumes a '", private$sampling$type,"' network-sampling process\n", sep = "")

      private$optStatus <- private$vem(control)
      invisible(private$optStatus)
    },
    #' @description clone of the current fit after splitting block \code{index} in two, via a
    #'   spectral bipartition of the sub-network it induces. Builds but does not fit the
    #'   candidate (see \code{candidates_split()}).
    #' @param index index (integer) of the block to split
    #' @param in_place replace \code{self}'s own fit (\code{TRUE}) or return a new object
    #'   (\code{FALSE}, the default)?
    #' @param base_net optional precomputed network to bipartition (as built internally at the
    #'   top of this method); lets \code{candidates_split()} avoid recomputing it once per
    #'   candidate.
    #' @return a new [`missSBM_fit`] with one more block, or \code{NULL} if \code{index} cannot
    #'   be split (its induced sub-network has zero variance)
    split = function(index, in_place = FALSE, base_net = NULL) {
      if (is.null(base_net)) {
        base_net <- self$imputedNetwork
        if (private$SBM$directed) base_net <- base_net %*% t(base_net)
      }
      cl0 <- private$SBM$memberships
      Q   <- private$SBM$nbBlocks

      A <- base_net[cl0 == index, cl0 == index]
      sdA <- sd(A)
      if (sdA == 0) return(NULL)

      A <- 1 / (1 + exp(-A / sdA))
      D <- 1 / sqrt(rowSums(abs(A)))
      L <- sweep(sweep(A, 1, D, "*"), 2, D, "*")
      Un <- eigen(L, symmetric = TRUE)$vectors[, 1:2]
      Un <- sweep(Un, 1, sqrt(rowSums(Un^2)), "/")
      bipartition <- kmeans_missSBM(Un, 2)

      split_labels <- bipartition
      split_labels[bipartition == 1] <- index
      split_labels[bipartition == 2] <- Q + 1
      candidate <- cl0
      candidate[candidate == index] <- split_labels
      candidate <- repair_empty_classes(candidate, Q + 1)

      private$build_candidate(candidate, in_place)
    },
    #' @description generate and cheaply trial-fit candidates obtained by splitting each
    #'   splittable block in two (see \code{split()}). A block is splittable if it has at
    #'   least 4 members and non-zero variance in its induced sub-network.
    #' @param control `r .rd_control_vem`; \code{maxIter} is overridden by \code{trial_niter}
    #' @param trial_niter `r .rd_trial_niter`
    #' @return a list of trial-fitted [`missSBM_fit`] candidates (one per splittable block)
    candidates_split = function(control = list(threshold = 1e-2, maxIter = 100, fixPointIter = 3, trace = TRUE), trial_niter = 2) {
      base_net <- self$imputedNetwork
      if (private$SBM$directed) base_net <- base_net %*% t(base_net)
      cl0 <- private$SBM$memberships
      Q   <- private$SBM$nbBlocks

      cl_splitable <- (1:Q)[tabulate(cl0, nbins = Q) >= 4]
      sds <- sapply(cl_splitable, function(k_) sd(base_net[cl0 == k_, cl0 == k_]))
      cl_splitable <- cl_splitable[sds > 0]
      if (length(cl_splitable) == 0) return(list())

      private$trial_fit_candidates(cl_splitable, function(k_) self$split(k_, base_net = base_net),
                                    control, trial_niter)
    },
    #' @description clone of the current fit after merging blocks \code{indices[1]} and
    #'   \code{indices[2]} into one. Builds but does not fit the candidate (see
    #'   \code{candidates_merge()}).
    #' @param indices indices (couple of integers) of the blocks to merge
    #' @param in_place replace \code{self}'s own fit (\code{TRUE}) or return a new object
    #'   (\code{FALSE}, the default)?
    #' @return a new [`missSBM_fit`] with one fewer block
    merge = function(indices, in_place = FALSE) {
      Q  <- private$SBM$nbBlocks
      cl0 <- repair_empty_classes(private$SBM$memberships, Q)
      cl0 <- factor(cl0, 1:Q)

      cl_merged <- cl0
      levels(cl_merged)[sort(indices)] <- indices[1]
      levels(cl_merged) <- as.character(1:(nlevels(cl0) - 1))
      candidate <- as.integer(cl_merged)

      private$build_candidate(candidate, in_place)
    },
    #' @description generate and cheaply trial-fit candidates obtained by merging pairs of
    #'   blocks (see \code{merge()}). Beyond \code{max_candidates} pairs (quadratic in the
    #'   number of blocks), only the most similar-connectivity pairs are tried.
    #' @param control `r .rd_control_vem`; \code{maxIter} is overridden by \code{trial_niter}
    #' @param max_candidates cap on the number of pairs tried. Default is 30.
    #' @param trial_niter `r .rd_trial_niter`
    #' @return a list of trial-fitted [`missSBM_fit`] candidates
    candidates_merge = function(control = list(threshold = 1e-2, maxIter = 100, fixPointIter = 3, trace = TRUE), max_candidates = 30, trial_niter = 2) {
      Q <- private$SBM$nbBlocks
      if (Q <= 1) return(list())

      pairs <- combn(Q, 2, simplify = FALSE)
      if (length(pairs) > max_candidates) {
        theta <- private$SBM$connectParam$mean
        score <- sapply(pairs, function(ij) {
          sqrt(sum((theta[ij[1], ] - theta[ij[2], ])^2) + sum((theta[, ij[1]] - theta[, ij[2]])^2))
        })
        pairs <- pairs[order(score)[1:max_candidates]]
      }

      private$trial_fit_candidates(pairs, function(couple) self$merge(couple), control, trial_niter)
    },
    #' @description recovers a degenerate fit (fewer occupied classes than its structural
    #'   \code{nbBlocks}, e.g. after a VEM component collapse) by filling the empty classes (see
    #'   \code{repair_empty_classes()}) and refitting the full VEM. Mutates \code{self} in place;
    #'   a no-op if the fit is not degenerate.
    #' @param control `r .rd_control_vem`
    #' @return invisibly, \code{self}
    repair = function(control = list(threshold = 1e-2, maxIter = 100, fixPointIter = 3, trace = TRUE)) {
      if (!is_degenerate(self)) return(invisible(self))
      candidate_labels <- repair_empty_classes(private$SBM$memberships, private$SBM$nbBlocks)
      candidate <- private$build_candidate(candidate_labels, in_place = FALSE)
      candidate$doVEM(control)
      private$adopt(candidate)
      invisible(self)
    },
    #' @description discrete node-swap polishing (Kernighan-Lin / greedy-ICL style): after VEM
    #'   convergence, tau is near-hard and its fixed point cannot relocate a single
    #'   misclassified node (only \code{split()}/\code{merge()} fix group-level mistakes). Each
    #'   sweep computes, for every node, the closed-form complete-data log-likelihood gain of
    #'   moving it to its best alternative class (theta/pi held fixed), applies the improving,
    #'   non-class-emptying moves, then runs a full VEM to resettle. Stops as soon as a sweep
    #'   fails to improve the ICL, mutates \code{self} in place, and never leaves the ICL worse
    #'   than before the call.
    #' @param control `r .rd_control_vem`
    #' @param max_sweeps maximum number of swap sweeps. Default is 10.
    #' @return invisibly, \code{self}
    polish = function(control = list(threshold = 1e-2, maxIter = 100, fixPointIter = 3, trace = TRUE), max_sweeps = 10) {
      best_icl <- self$ICL
      for (sweep in seq_len(max_sweeps)) {
        Q <- private$SBM$nbBlocks
        if (Q <= 1) break

        ## a degenerate fit breaks self$indMemberships downstream; try to recover it first
        if (is_degenerate(self)) {
          self$repair(control)
          best_icl <- self$ICL
          if (is_degenerate(self)) break
        }
        cl <- private$SBM$memberships
        N  <- length(cl)
        log_tau <- private$SBM$polish_log_tau(private$sampling$log_lambda(private$SBM$indMemberships),
                                              nu = self$imputations)

        current_score <- log_tau[cbind(seq_len(N), cl)]
        log_tau[cbind(seq_len(N), cl)] <- -Inf # exclude the current class from the search
        best_alt   <- max.col(log_tau, ties.method = "first")
        gain       <- log_tau[cbind(seq_len(N), best_alt)] - current_score

        new_cl <- cl
        class_size <- tabulate(cl, nbins = Q)
        moved <- FALSE
        for (i in order(gain, decreasing = TRUE)) {
          if (gain[i] <= 0) break
          from <- new_cl[i]
          if (class_size[from] <= 1) next # would empty a class
          new_cl[i] <- best_alt[i]
          class_size[from]      <- class_size[from] - 1
          class_size[best_alt[i]] <- class_size[best_alt[i]] + 1
          moved <- TRUE
        }
        if (!moved) break

        candidate <- private$build_candidate(new_cl, in_place = FALSE)
        candidate$doVEM(control)
        ## reject a candidate whose VEM refit collapsed a class, even if its ICL looks better:
        ## it would leave self degenerate (see the guard above)
        if (!is_degenerate(candidate) && candidate$ICL < best_icl) {
          ## with its imputations for 'degree' (unlike split()/merge(), polish() must leave self
          ## immediately usable)
          private$adopt(candidate)
          best_icl         <- candidate$ICL
        } else break
      }
      invisible(self)
    },
    #' @description show method for missSBM_fit
    show = function() {
      cat("missSBM-fit\n")
      cat("==================================================================\n")
      cat("Structure for storing an SBM fitted under missing data condition  \n")
      cat("==================================================================\n")
      cat("* Useful fields (first 2 special objects themselves with methods) \n")
      cat("  $fittedSBM (the adjusted stochastic block model)                \n")
      cat("  $fittedSampling (the estimated sampling process)                \n")
      cat("  $imputedNetwork (the adjacency matrix with imputed values)      \n")
      cat("  $monitoring, $ICL, $loglik, $vExpec, $penalty                  \n")
      cat("* S3 methods                                                      \n")
      cat("  plot, coef, fitted, predict, print                              \n")
    },
    #' @description User friendly print method
    print = function() { self$show() }
  ),
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## ACTIVE BINDING
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  active = list(
    #' @field fittedSBM the fitted SBM with class [`SimpleSBM_fit_noCov`], [`SimpleSBM_fit_withCov`], [`SimpleSBM_fit_degree`] or
    #' [`SimpleSBM_fit_doubleStandard`] inheriting from class [`sbm::SimpleSBM_fit`]
    fittedSBM = function(value) {private$SBM},
    #' @field fittedSampling  the fitted sampling, inheriting from class [`networkSampling`] and corresponding fits
    fittedSampling = function(value) {private$sampling},
    #' @field imputedNetwork The network data as a matrix with NAs values imputed with the current model
    imputedNetwork = function(value) {
      res <- private$SBM$networkData + private$imputed_values()
      if (!private$SBM$directed) res <- res + t(res)
      res
    },
    #' @field monitoring a list carrying information about the optimization process
    monitoring     = function(value) {private$optStatus},
    #' @field occupiedBlocks the number of classes actually occupied by at least one node; can be
    #'   less than \code{fittedSBM$nbBlocks} for an over-specified fit whose VEM has collapsed one
    #'   or more classes (see \code{repair()})
    occupiedBlocks = function(value) {length(unique(private$SBM$memberships))},
    #' @field degenerate \code{TRUE} if \code{occupiedBlocks < fittedSBM$nbBlocks}
    degenerate     = function(value) {is_degenerate(self)},
    #' @field imputations the variational parameters of the missing dyads (sparse matrix with
    #'   their pattern), for the designs whose missing dyads cannot be integrated out
    #'   ([`missSBM_fit_degree`]); \code{NULL} for the other designs, which integrate them out
    #'   given the blocks (see \code{imputedNetwork} for the imputed network of any design)
    imputations = function(value) {NULL},
    #' @field entropyImputed the entropy of the variational distribution of the missing dyads (0
    #'   when they are integrated out given the blocks)
    entropyImputed = function(value) {private$entropy_missing()},
    #' @field entropy the entropy of the variational distribution: of the blocks, and of the
    #'   missing dyads when they are not integrated out
    entropy = function(value) {private$SBM$entropy + self$entropyImputed},
    #' @field vExpec double: variational expectation of the log-likelihood of the observed data
    #'   (the observed dyads and the sampling matrix) and of the blocks, and of the missing dyads
    #'   when they are not integrated out
    vExpec  = function(value) {
      private$sampling$vExpec + private$SBM$vExpec + private$vExpec_missing()
    },
    #' @field penalty double, value of the penalty term in the ICL: the connectivity of the SBM
    #'   (and the effects of the covariates) counts the observed dyads, on which it is
    #'   estimated, the parameters of the sampling all the dyads (or all the nodes), as the
    #'   sampling matrix is fully observed
    penalty = function(value) {private$SBM$penalty + private$sampling$penalty},
    #' @field loglik double: approximation of the log-likelihood (variational lower bound) reached
    loglik  = function(value) {self$vExpec + self$entropy},
    #' @field ICL double: the ICL (Integrated Classification Likelihood, the smaller the better),
    #'   built on the observed data (the observed dyads and the sampling matrix), the missing dyads
    #'   being integrated out: -2 times the variational lower bound of the log-likelihood of the
    #'   observed data and of the blocks, evaluated at the MAP memberships (hard assignment of each
    #'   node to its most probable block), plus the penalty. When the missing dyads cannot be
    #'   integrated out ([`missSBM_fit_degree`]), the bound includes the expected log-likelihood and
    #'   the entropy of their variational distribution.
    ICL    = function(value) {
      Z <- .map_indicator(private$SBM$probMemberships)
      J <- private$sampling$vExpec_at(Z) + private$SBM$vExpec_at(Z) + private$vExpec_missing(Z) +
        self$entropyImputed
      -2 * J + self$penalty
    }
  )
)

#' An R6 class to represent an SBM fit under the double-standard sampling
#'
#' @description Inherits from [`missSBM_fit`]. A dyad equal to 1 (resp. 0) is observed with
#' probability p1 (resp. p0): the sampling depends on the value of each dyad, but the missing
#' dyads are still integrated out given the blocks (a missing dyad between blocks q and l is an
#' edge with probability \eqn{\nu_{ql}}, field \code{blockImputation} of
#' [`doubleStandardSampling_fit`]). The missing dyads tie the connectivity to (p0, p1): they are
#' updated jointly, by an EM on the missing dyads iterated to convergence at each M-step (see
#' [`SimpleSBM_fit_doubleStandard`]).
#'
#' Build it with [new_missSBM_fit()].
#'
#' @include R6Class-simpleSBM_fit.R
#' @include R6Class-networkSampling_fit.R
missSBM_fit_doubleStandard <-
  R6::R6Class(classname = "missSBM_fit_doubleStandard",
  inherit = missSBM_fit,
  private = list(
    designs = "double-standard",
    make_SBM = function(partlyObservedNet, clusterInit, covariates) {
      if (length(covariates) > 0) return(super$make_SBM(partlyObservedNet, clusterInit, covariates))
      SimpleSBM_fit_doubleStandard$new(partlyObservedNet, clusterInit)
    },
    make_sampling = function(partlyObservedNet, netSampling, clusterInit) {
      doubleStandardSampling_fit$new(partlyObservedNet, clustering_indicator(clusterInit),
                                     private$SBM$connectParam$mean)
    },
    ## the missing dyads tie the connectivity to (p0, p1): joint update by the SBM
    m_step = function() {
      psi <- private$SBM$update_parameters(private$sampling$parameters)
      private$sampling$update_parameters(Z = private$SBM$probMemberships,
                                         theta = private$SBM$connectParam$mean, psi = psi)
    },
    ## the posterior given the blocks, averaged over the memberships, at the missing dyads
    imputed_values = function() {
      .bilinear_at_pattern(private$SBM$probMemberships, private$sampling$blockImputation,
                           private$partlyObservedNet$samplingMatrixBar)
    }
  )
)

#' An R6 class to represent an SBM fit under the degree sampling
#'
#' @description Inherits from [`missSBM_fit`]. A node is observed with a probability that depends
#' on its degree, i.e. on a whole row of the network: the missing dyads cannot be integrated out
#' given the blocks. Their variational distribution is factorized, with one parameter per missing
#' dyad (the field \code{imputations}), and the expectation of the sampling term is bounded below
#' by the bound of Jaakkola and Jordan. The variational EM runs in three stages, each stopping on
#' the objective it increases:
#' 1. the SBM part on the observed dyads, stopping on its bound (the VEM of a MAR design);
#' 2. the sampling part (imputations, (a, b), zeta) given the SBM part, to convergence;
#' 3. the coordinate ascent of the bound of the model in all the variables: the blocks and the
#'    connectivity are updated on the network completed by the imputations, the sampling part
#'    converged at each M-step.
#' Starting the coordinate ascent from stages 1 and 2 avoids its poor local optima from the
#' initial clustering.
#'
#' Build it with [new_missSBM_fit()].
missSBM_fit_degree <-
  R6::R6Class(classname = "missSBM_fit_degree",
  inherit = missSBM_fit,
  private = list(
    nu      = NULL, # imputations of the missing dyads (sparse matrix with their pattern)
    designs = "degree",
    make_SBM = function(partlyObservedNet, clusterInit, covariates) {
      if (length(covariates) > 0) return(super$make_SBM(partlyObservedNet, clusterInit, covariates))
      SimpleSBM_fit_degree$new(partlyObservedNet, clusterInit)
    },
    make_sampling = function(partlyObservedNet, netSampling, clusterInit) {
      degreeSampling_fit$new(partlyObservedNet, clustering_indicator(clusterInit),
                             private$SBM$connectParam$mean)
    },

    ## the fit and its snapshots carry the imputations
    adopt = function(candidate) {
      super$adopt(candidate)
      private$nu <- candidate$imputations
    },
    snapshot = function() c(super$snapshot(), list(nu = private$nu)),
    restore  = function(state) {
      super$restore(state)
      private$nu <- state$nu
    },

    ## the VEM in three stages (see the description of the class)
    vem = function(control) {
      reorder <- function() private$SBM$reorder()
      theta   <- function() private$SBM$connectParam$mean
      stage <- function(name, e_step, m_step, get_loglik, get_theta) {
        res <- run_VEM(control, init_stop = FALSE, e_step, m_step, get_loglik, get_theta,
                       private$snapshot, private$restore, reorder)
        res$stage <- name
        res
      }
      s1 <- stage("SBM on the observed dyads",
        e_step     = function(fixPointIter) for (i in seq.int(fixPointIter)) private$SBM$update_blocks(),
        m_step     = function() private$SBM$update_parameters(),
        get_loglik = function() private$SBM$loglik,
        get_theta  = theta)
      ## stage 2: the sampling part given the SBM part, to convergence
      elbo0 <- self$loglik
      private$fit_sampling()
      s2 <- data.frame(iteration = max(s1$iteration) + 1:2, delta_parameters = NA, delta_objective = NA,
                       elbo = c(elbo0, self$loglik), stage = "sampling given the SBM")
      s3 <- stage("coordinate ascent",
        e_step     = function(fixPointIter) for (i in seq.int(fixPointIter)) private$SBM$update_blocks(nu = private$nu),
        m_step     = function() {
          private$SBM$update_parameters(private$nu)
          private$fit_sampling()
        },
        get_loglik = function() self$loglik,
        get_theta  = theta)
      s3$iteration <- s3$iteration + max(s2$iteration)
      rbind(s1, s2, s3)
    },

    ## the sampling part (imputations nu, zeta, (a, b)) given the SBM part, iterated to
    ## convergence, as the EM of 'double-standard' on the missing dyads in its M-step: it only
    ## involves the missing dyads, and one step per iteration of the VEM stopped it early
    fit_sampling = function(tol = 1e-8, maxit = 1000) {
      for (k in seq_len(maxit)) {
        psi_old <- private$sampling$parameters
        nu_old  <- if (is.null(private$nu)) NULL else private$nu@x
        private$nu <- private$sampling$update_imputation(private$SBM$imputation)
        private$sampling$update_parameters(private$nu)
        if (!is.null(nu_old) &&
            max(abs(private$sampling$parameters - psi_old), abs(private$nu@x - nu_old)) < tol) break
      }
      invisible(k)
    },

    ## the imputations, variational parameters of the sampling (computed from the SBM part
    ## before the first stage 2)
    imputed_values = function() {
      if (is.null(private$nu)) private$sampling$update_imputation(private$SBM$imputation) else private$nu
    },
    ## the expected log-likelihood of the missing dyads under their imputations, and the entropy
    ## of the imputations
    vExpec_missing = function(Z = NULL) {
      if (is.null(Z)) private$SBM$vExpec_imputed(private$imputed_values())
      else private$SBM$vExpec_imputed(private$imputed_values(), Z)
    },
    entropy_missing = function() {
      ## operate on the stored values only (nu is sparse, nonzero only at missing dyads):
      ## `xlogx(1 - nu)` would densify the whole N x N matrix
      nu_x <- private$imputed_values()@x
      - sum(xlogx(nu_x) + xlogx(1 - nu_x))
    }
  ),
  active = list(
    #' @field imputations the variational parameters of the missing dyads (sparse matrix with
    #'   their pattern), \code{NULL} before the first fit
    imputations = function(value) {private$nu}
  )
)

#' Build the fit of an SBM with missing data
#'
#' Chooses the class of the fit from the sampling design: [`missSBM_fit_doubleStandard`] for
#' "double-standard", [`missSBM_fit_degree`] for "degree", [`missSBM_fit`] for the other designs,
#' whose missing dyads are integrated out given the blocks.
#'
#' @param partlyObservedNet An object with class [`partlyObservedNetwork`].
#' @param netSampling The sampling design (see [estimateMissSBM()]).
#' @param clusterInit Initial clustering: a vector with size the number of nodes. The number of
#'   blocks is deduced from its number of levels.
#' @param useCov logical. Should the covariates of \code{partlyObservedNet}, if any, be used in the
#'   SBM (and not only in the sampling design)? Default is TRUE.
#' @return an object inheriting from [`missSBM_fit`], not fitted yet (see its method
#'   \code{doVEM()})
#' @keywords internal
new_missSBM_fit <- function(partlyObservedNet, netSampling, clusterInit, useCov = TRUE) {
  generator <- switch(class_missSBM_fit(netSampling),
    "missSBM_fit_doubleStandard" = missSBM_fit_doubleStandard,
    "missSBM_fit_degree"         = missSBM_fit_degree,
    missSBM_fit)
  generator$new(partlyObservedNet, netSampling, clusterInit, useCov)
}

## the class of the fit of a sampling design
class_missSBM_fit <- function(netSampling) {
  switch(netSampling,
    "double-standard" = "missSBM_fit_doubleStandard",
    "degree"          = "missSBM_fit_degree",
    "missSBM_fit")
}

## PUBLIC S3 METHODS FOR missSBMfit
## =========================================================================================

## Auxiliary function to check the given class of an object
is_missSBMfit <- function(Robject) {inherits(Robject, "missSBM_fit")}

#' Extract model fitted values from object  [`missSBM_fit`], return by [estimateMissSBM()]
#'
#' @name fitted.missSBM_fit
#'
#' @param object an R6 object with class [`missSBM_fit`]
#' @param ... additional parameters for S3 compatibility.
#'
#' @return A matrix of estimated probabilities of connection
#'
#' @importFrom stats fitted
#' @examples
#' ## a fit of the French political blogosphere, 30% of its dyads missing
#' adjMatrix <- missSBM::frenchblog2007 %>%
#'   igraph::as_adjacency_matrix(sparse = FALSE) %>%
#'   missSBM::observeNetwork(sampling = "dyad", parameters = 0.7)
#' collection <- estimateMissSBM(adjMatrix, 1:3, "dyad",
#'   control = missSBM_param(trace = FALSE, iterates = 0))
#' myModel <- collection$bestModel
#' fitted(myModel)[1:5, 1:5]
#' @export
fitted.missSBM_fit <- function(object, ...) {
  stopifnot(is_missSBMfit(object))
  fitted(object$fittedSBM)
}

#' Prediction of a [`missSBM_fit`] (i.e. network with imputed missing dyads)
#'
#' @name predict.missSBM_fit
#'
#' @param object an R6 object with class [`missSBM_fit`]
#' @param ... additional parameters for S3 compatibility.
#'
#' @return an adjacency matrix between pairs of nodes. Missing dyads are imputed with
#' their expected values, i.e. by there estimated probabilities of connection under the missing SBM.
#'
#' @importFrom stats predict
#' @examples
#' ## a fit of the French political blogosphere, 30% of its dyads missing
#' adjMatrix <- missSBM::frenchblog2007 %>%
#'   igraph::as_adjacency_matrix(sparse = FALSE) %>%
#'   missSBM::observeNetwork(sampling = "dyad", parameters = 0.7)
#' collection <- estimateMissSBM(adjMatrix, 1:3, "dyad",
#'   control = missSBM_param(trace = FALSE, iterates = 0))
#' myModel <- collection$bestModel
#' ## the observed dyads, and the imputations of the missing ones
#' predict(myModel)[1:5, 1:5]
#' @export
predict.missSBM_fit <- function(object, ...) {
  stopifnot(is_missSBMfit(object))
  object$imputedNetwork
}

#' Summary method for a [`missSBM_fit`]
#'
#' @name summary.missSBM_fit
#'
#' @param object an R6 object with class [`missSBM_fit`]
#' @param ... additional parameters for S3 compatibility.
#'
#' @return a basic printing output
#'
#' @method summary missSBM_fit
#' @examples
#' ## a fit of the French political blogosphere, 30% of its dyads missing
#' adjMatrix <- missSBM::frenchblog2007 %>%
#'   igraph::as_adjacency_matrix(sparse = FALSE) %>%
#'   missSBM::observeNetwork(sampling = "dyad", parameters = 0.7)
#' collection <- estimateMissSBM(adjMatrix, 1:3, "dyad",
#'   control = missSBM_param(trace = FALSE, iterates = 0))
#' myModel <- collection$bestModel
#' summary(myModel)
#' @export
summary.missSBM_fit <- function(object, ...) {
  stopifnot(is_missSBMfit(object))
  object$show()
}

#' Visualization for an object [`missSBM_fit`]
#'
#' @description Plot function for the various fields of a [`missSBM_fit`]: the fitted
#' SBM (network or connectivity), and a plot monitoring the optimization.
#'
#' @return a ggplot object
#'
#' @name plot.missSBM_fit
#'
#' @param x an object with class [`missSBM_fit`]
#' @param type the type specifies the field to plot, either "imputed", "expected", "meso",  or "monitoring"
#' @param dimLabels : a list of two characters specifying the labels of the nodes. Default to \code{list(row= 'node',col = 'node')})
#' @param ... additional parameters for S3 compatibility. Not used
#' @examples
#' ## a fit of the French political blogosphere, 30% of its dyads missing
#' adjMatrix <- missSBM::frenchblog2007 %>%
#'   igraph::as_adjacency_matrix(sparse = FALSE) %>%
#'   missSBM::observeNetwork(sampling = "dyad", parameters = 0.7)
#' collection <- estimateMissSBM(adjMatrix, 1:3, "dyad",
#'   control = missSBM_param(trace = FALSE, iterates = 0))
#' myModel <- collection$bestModel
#' plot(myModel, "expected")
#' plot(myModel, "imputed")
#' plot(myModel, "monitoring")
#' @export
#' @import ggplot2
#' @importFrom rlang .data
#' @importFrom sbm plotMyMatrix
plot.missSBM_fit <- function(x, type = c("imputed", "expected", "meso", "monitoring"), dimLabels = list(row= 'node',col = 'node'), ...) {
  stopifnot(is_missSBMfit(x))
  type <- match.arg(type)
  gg_obj <- switch(type,
    "expected"   = plotMyMatrix(x$fittedSBM$expectation, dimLabels, list(row = x$fittedSBM$memberships)),
    "meso"       = x$fittedSBM$plot("meso"),
    "imputed"    = plotMyMatrix(as.matrix(predict(x)), dimLabels,  list(row = x$fittedSBM$memberships)),
    "monitoring" = ggplot(x$monitoring, aes(x = .data$iteration, y = .data$elbo)) + geom_line() + theme_bw()
  )
  if (type != "meso") gg_obj ## return ggobject unless igraph is invoked
}

#' Extract model coefficients
#'
#' @description Extracts model coefficients from objects [`missSBM_fit`] returned by [estimateMissSBM()]
#'
#' @name coef.missSBM_fit
#'
#' @param object an R6 object with class [`missSBM_fit`]
#' @param type type of parameter that should be extracted. Either "mixture" (default), "connectivity", "covariates" or "sampling"
#' @param ... additional parameters for S3 compatibility. Not used
#' @return A vector or matrix of coefficients extracted from the missSBM_fit model.
#'
#' @examples
#' ## a fit of the French political blogosphere, 30% of its dyads missing
#' adjMatrix <- missSBM::frenchblog2007 %>%
#'   igraph::as_adjacency_matrix(sparse = FALSE) %>%
#'   missSBM::observeNetwork(sampling = "dyad", parameters = 0.7)
#' collection <- estimateMissSBM(adjMatrix, 1:3, "dyad",
#'   control = missSBM_param(trace = FALSE, iterates = 0))
#' myModel <- collection$bestModel
#' coef(myModel, "mixture")
#' coef(myModel, "connectivity")
#' coef(myModel, "sampling")
#' @export
coef.missSBM_fit <- function(object, type = c("mixture", "connectivity", "covariates", "sampling"), ...) {
  stopifnot(is_missSBMfit(object))
  switch(match.arg(type),
         mixture      = object$fittedSBM$blockProp,
         connectivity = object$fittedSBM$connectParam,
         covariates   = object$fittedSBM$covarParam,
         sampling     = object$fittedSampling$parameters)
}
