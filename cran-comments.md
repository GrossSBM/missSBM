# missSBM 1.2.1

This update was requested by the CRAN team, who reported the test failure of missSBM 1.2.0 on
the CRAN check machines and asked to correct it before 2027-01-11. It fixes the failure on
r-devel-linux-x86_64-debian-gcc, r-devel-linux-x86_64-fedora-clang,
r-devel-linux-x86_64-fedora-gcc and r-release-linux-x86_64
(https://cran.r-project.org/web/checks/check_results_missSBM.html), in
`test-consistency-on-fully-observed-network.R`. The test compared the ICL of a collection of
models, which repairs a fit whose variational EM empties a class, to that of a single fit without
this repair. On the network of the test, the initial spectral clustering depends on rounding
errors (the leading eigenvalue is multiple, the graph having several connected components): on
these machines, the variational EM emptied a class and only the collection repaired it. The test
now accounts for the repair. The failure was reproduced locally by rotating the basis of the
eigenspace. No change in the code of the package.

## Tested environments

* local: Ubuntu Linux 24.04, R-release, GCC
* win-builder: R-oldrelease, R-release, R-devel
* GitHub Actions (R-CMD-check.yaml): Ubuntu (R-devel, R-release, R-oldrel-1), Windows
  (R-release), macOS (R-release)

## R CMD check results

0 errors | 0 warnings | 2 notes

* checking CRAN incoming feasibility ... NOTE
  Days since last update: 5

  This quick update was requested by the CRAN team, to fix the test failure of 1.2.0 on the
  CRAN machines (see above).

* checking compilation flags used ... NOTE
  Compilation used the following non-portable flag(s): '-mno-omit-leaf-frame-pointer'

  This flag comes from the local R configuration, not from the package.

## Reverse dependencies

gsbm (Suggests) uses missSBM in its vignette (`estimateMissSBM(A, 1:10, "node")`): this call is
unchanged in missSBM 1.2.1.
