## Update

This version fixes test failures with the upcoming igraph 3.0.0, reported by
the igraph maintainers. `igraph::as_adjacency_matrix()` will use edge weights by
default, and the package now drops them before the conversion. The package works
with both the current CRAN version and the development version of igraph.

`hnethist()` and `multinethist()` also accept more input classes, so that the
estimation functions share the same single-layer inputs.

## R CMD check results

0 errors | 0 warnings | 0 notes
