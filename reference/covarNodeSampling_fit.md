# Class for fitting a node-centered sampling with covariate

Class for fitting a node-centered sampling with covariate

## Super classes

[`networkSampling`](https://grosssbm.github.io/missSBM/reference/networkSampling.md)
-\>
[`networkSampling_fit`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.md)
-\>
[`networkSamplingNodes_fit`](https://grosssbm.github.io/missSBM/reference/networkSamplingNodes_fit.md)
-\> `covarNodeSampling_fit`

## Methods

### Public methods

- [`covarNodeSampling_fit$new()`](#method-covarNodeSampling_fit-initialize)

- [`covarNodeSampling_fit$vExpec_at()`](#method-covarNodeSampling_fit-vExpec_at)

- [`covarNodeSampling_fit$clone()`](#method-covarNodeSampling_fit-clone)

Inherited methods

- [`networkSampling$print()`](https://grosssbm.github.io/missSBM/reference/networkSampling.html#method-print)
- [`networkSampling_fit$log_lambda()`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.html#method-log_lambda)
- [`networkSampling_fit$reorder()`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.html#method-reorder)
- [`networkSampling_fit$show()`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.html#method-show)
- [`networkSampling_fit$update_parameters()`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.html#method-update_parameters)

------------------------------------------------------------------------

### `covarNodeSampling_fit$new()`

constructor

#### Usage

    covarNodeSampling_fit$new(partlyObservedNetwork, ...)

#### Arguments

- `partlyObservedNetwork`:

  a object with class partlyObservedNetwork representing the observed
  data with possibly missing entries

- `...`:

  used for compatibility

------------------------------------------------------------------------

### `covarNodeSampling_fit$vExpec_at()`

the variational expectation of the log-likelihood of the sampling

#### Usage

    covarNodeSampling_fit$vExpec_at(Z = NULL)

#### Arguments

- `Z`:

  not used: the sampling does not depend on the blocks

------------------------------------------------------------------------

### `covarNodeSampling_fit$clone()`

The objects of this class are cloneable with this method.

#### Usage

    covarNodeSampling_fit$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.
