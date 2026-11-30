# An R6 class to represent an SBM fit under the degree sampling

Inherits from
[`missSBM_fit`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.md).
A node is observed with a probability that depends on its degree, i.e.
on a whole row of the network: the missing dyads cannot be integrated
out given the blocks. Their variational distribution is factorized, with
one parameter per missing dyad (the field `imputations`), and the
expectation of the sampling term is bounded below by the bound of
Jaakkola and Jordan. The variational EM runs in three stages, each
stopping on the objective it increases:

1.  the SBM part on the observed dyads, stopping on its bound (the VEM
    of a MAR design);

2.  the sampling part (imputations, (a, b), zeta) given the SBM part, to
    convergence;

3.  the coordinate ascent of the bound of the model in all the
    variables: the blocks and the connectivity are updated on the
    network completed by the imputations, the sampling part converged at
    each M-step. Starting the coordinate ascent from stages 1 and 2
    avoids its poor local optima from the initial clustering.

Build it with
[`new_missSBM_fit()`](https://grosssbm.github.io/missSBM/reference/new_missSBM_fit.md).

## Super class

[`missSBM_fit`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.md)
-\> `missSBM_fit_degree`

## Active bindings

- `imputations`:

  the variational parameters of the missing dyads (sparse matrix with
  their pattern), `NULL` before the first fit

## Methods

### Public methods

- [`missSBM_fit_degree$clone()`](#method-missSBM_fit_degree-clone)

Inherited methods

- [`missSBM_fit$candidates_merge()`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.html#method-candidates_merge)
- [`missSBM_fit$candidates_split()`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.html#method-candidates_split)
- [`missSBM_fit$doVEM()`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.html#method-doVEM)
- [`missSBM_fit$initialize()`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.html#method-initialize)
- [`missSBM_fit$merge()`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.html#method-merge)
- [`missSBM_fit$polish()`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.html#method-polish)
- [`missSBM_fit$print()`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.html#method-print)
- [`missSBM_fit$repair()`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.html#method-repair)
- [`missSBM_fit$show()`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.html#method-show)
- [`missSBM_fit$split()`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.html#method-split)

------------------------------------------------------------------------

### `missSBM_fit_degree$clone()`

The objects of this class are cloneable with this method.

#### Usage

    missSBM_fit_degree$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.
