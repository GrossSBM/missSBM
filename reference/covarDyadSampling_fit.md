# Class for fitting a dyad sampling with covariates

Class for fitting a dyad sampling with covariates

## Super classes

[`networkSampling`](https://grosssbm.github.io/missSBM/reference/networkSampling.md)
-\>
[`networkSampling_fit`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.md)
-\>
[`networkSamplingDyads_fit`](https://grosssbm.github.io/missSBM/reference/networkSamplingDyads_fit.md)
-\> `covarDyadSampling_fit`

## Methods

### Public methods

- [`covarDyadSampling_fit$new()`](#method-covarDyadSampling_fit-initialize)

- [`covarDyadSampling_fit$vExpec_at()`](#method-covarDyadSampling_fit-vExpec_at)

- [`covarDyadSampling_fit$clone()`](#method-covarDyadSampling_fit-clone)

Inherited methods

- [`networkSampling$print()`](https://grosssbm.github.io/missSBM/reference/networkSampling.html#method-print)
- [`networkSampling_fit$log_lambda()`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.html#method-log_lambda)
- [`networkSampling_fit$reorder()`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.html#method-reorder)
- [`networkSampling_fit$show()`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.html#method-show)
- [`networkSampling_fit$update_parameters()`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.html#method-update_parameters)

------------------------------------------------------------------------

### `covarDyadSampling_fit$new()`

constructor

#### Usage

    covarDyadSampling_fit$new(partlyObservedNetwork, ...)

#### Arguments

- `partlyObservedNetwork`:

  a object with class partlyObservedNetwork representing the observed
  data with possibly missing entries

- `...`:

  used for compatibility

------------------------------------------------------------------------

### `covarDyadSampling_fit$vExpec_at()`

the variational expectation of the log-likelihood of the sampling

#### Usage

    covarDyadSampling_fit$vExpec_at(Z = NULL)

#### Arguments

- `Z`:

  not used: the sampling does not depend on the blocks

------------------------------------------------------------------------

### `covarDyadSampling_fit$clone()`

The objects of this class are cloneable with this method.

#### Usage

    covarDyadSampling_fit$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.
