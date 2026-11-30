# Build the fit of an SBM with missing data

Chooses the class of the fit from the sampling design:
[`missSBM_fit_doubleStandard`](https://grosssbm.github.io/missSBM/reference/missSBM_fit_doubleStandard.md)
for "double-standard",
[`missSBM_fit_degree`](https://grosssbm.github.io/missSBM/reference/missSBM_fit_degree.md)
for "degree",
[`missSBM_fit`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.md)
for the other designs, whose missing dyads are integrated out given the
blocks.

## Usage

``` r
new_missSBM_fit(partlyObservedNet, netSampling, clusterInit, useCov = TRUE)
```

## Arguments

- partlyObservedNet:

  An object with class
  [`partlyObservedNetwork`](https://grosssbm.github.io/missSBM/reference/partlyObservedNetwork.md).

- netSampling:

  The sampling design (see
  [`estimateMissSBM()`](https://grosssbm.github.io/missSBM/reference/estimateMissSBM.md)).

- clusterInit:

  Initial clustering: a vector with size the number of nodes. The number
  of blocks is deduced from its number of levels.

- useCov:

  logical. Should the covariates of `partlyObservedNet`, if any, be used
  in the SBM (and not only in the sampling design)? Default is TRUE.

## Value

an object inheriting from
[`missSBM_fit`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.md),
not fitted yet (see its method `doVEM()`)
