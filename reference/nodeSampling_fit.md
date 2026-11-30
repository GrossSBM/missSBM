# Class for fitting a node sampling

Class for fitting a node sampling

## Super classes

[`networkSampling`](https://grosssbm.github.io/missSBM/reference/networkSampling.md)
-\>
[`networkSampling_fit`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.md)
-\>
[`networkSamplingNodes_fit`](https://grosssbm.github.io/missSBM/reference/networkSamplingNodes_fit.md)
-\> `nodeSampling_fit`

## Methods

### Public methods

- [`nodeSampling_fit$new()`](#method-nodeSampling_fit-initialize)

- [`nodeSampling_fit$vExpec_at()`](#method-nodeSampling_fit-vExpec_at)

- [`nodeSampling_fit$clone()`](#method-nodeSampling_fit-clone)

Inherited methods

- [`networkSampling$print()`](https://grosssbm.github.io/missSBM/reference/networkSampling.html#method-print)
- [`networkSampling_fit$log_lambda()`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.html#method-log_lambda)
- [`networkSampling_fit$reorder()`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.html#method-reorder)
- [`networkSampling_fit$show()`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.html#method-show)
- [`networkSampling_fit$update_parameters()`](https://grosssbm.github.io/missSBM/reference/networkSampling_fit.html#method-update_parameters)

------------------------------------------------------------------------

### `nodeSampling_fit$new()`

constructor

#### Usage

    nodeSampling_fit$new(partlyObservedNetwork, ...)

#### Arguments

- `partlyObservedNetwork`:

  a object with class partlyObservedNetwork representing the observed
  data with possibly missing entries

- `...`:

  used for compatibility

------------------------------------------------------------------------

### `nodeSampling_fit$vExpec_at()`

the variational expectation of the log-likelihood of the sampling

#### Usage

    nodeSampling_fit$vExpec_at(Z = NULL)

#### Arguments

- `Z`:

  not used: the sampling does not depend on the blocks

------------------------------------------------------------------------

### `nodeSampling_fit$clone()`

The objects of this class are cloneable with this method.

#### Usage

    nodeSampling_fit$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.
