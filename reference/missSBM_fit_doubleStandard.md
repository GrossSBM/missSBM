# An R6 class to represent an SBM fit under the double-standard sampling

Inherits from
[`missSBM_fit`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.md).
A dyad equal to 1 (resp. 0) is observed with probability p1 (resp. p0):
the sampling depends on the value of each dyad, but the missing dyads
are still integrated out given the blocks (a missing dyad between blocks
q and l is an edge with probability \\\nu\_{ql}\\, field
`blockImputation` of
[`doubleStandardSampling_fit`](https://grosssbm.github.io/missSBM/reference/doubleStandardSampling_fit.md)).
The missing dyads tie the connectivity to (p0, p1): they are updated
jointly, by an EM on the missing dyads iterated to convergence at each
M-step (see
[`SimpleSBM_fit_doubleStandard`](https://grosssbm.github.io/missSBM/reference/SimpleSBM_fit_doubleStandard.md)).

Build it with
[`new_missSBM_fit()`](https://grosssbm.github.io/missSBM/reference/new_missSBM_fit.md).

## Super class

[`missSBM_fit`](https://grosssbm.github.io/missSBM/reference/missSBM_fit.md)
-\> `missSBM_fit_doubleStandard`

## Methods

### Public methods

- [`missSBM_fit_doubleStandard$clone()`](#method-missSBM_fit_doubleStandard-clone)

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

### `missSBM_fit_doubleStandard$clone()`

The objects of this class are cloneable with this method.

#### Usage

    missSBM_fit_doubleStandard$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.
