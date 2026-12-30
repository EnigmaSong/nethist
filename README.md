
<!-- README.md is generated from README.Rmd. Please edit that file -->

# nethist

<!-- badges: start -->

[![R-CMD-check](https://github.com/EnigmaSong/nethist/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/EnigmaSong/nethist/actions/workflows/R-CMD-check.yaml)
[![Lifecycle:
stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![CRAN
status](https://www.r-pkg.org/badges/version/nethist)](https://CRAN.R-project.org/package=nethist)
<!-- badges: end -->

**nethist** is an R package for estimating graphons with network
histograms. A network histogram approximates the graphon (Wolfe and
Olhede 2013) of a network by a blockmodel. The package implements the
profile-likelihood method of Olhede and Wolfe (2014) and the
least-squares method of Gao et al. (2015), which estimate a graphon from
a single-layer network, and the method of Song and Olhede (2026), which
extends the network histogram to multilayer networks. It also provides
functions for selecting the bandwidth, examining the network topology,
and visualizing vertex covariates. The input is an undirected simple
graph, given as an `igraph` object or an adjacency matrix.

## Installation

[![CRAN
downloads](https://cranlogs.r-pkg.org/badges/nethist)](https://cran.r-project.org/package=nethist)

You can install the released version of nethist from
[CRAN](https://CRAN.R-project.org/package=nethist) with:

``` r
install.packages("nethist")
```

You can install the development version of nethist from
[GitHub](https://github.com/) with:

``` r
# install.packages("pak")
pak::pak("EnigmaSong/nethist")
```

## Example

The single-layer examples use the political blog dataset `polblog`, and
the multilayer example uses the Indian village dataset `IndianVil`. Both
datasets are included in the package.

### Network histogram

``` r
library(nethist)
```

The following figure displays the adjacency matrix of `polblog`. Red
cells indicate edges between blogs.

<img src="man/figures/README-summary-1.png" alt="" width="100%" />

We estimate a network histogram with a user-specified bandwidth and plot
it.

``` r
set.seed(42)
hist_polblog <- nethist(polblog, h = 72)
plot(hist_polblog)
```

<img src="man/figures/README-example-1.png" alt="" width="100%" />

### Plotting options

The block labels have no particular order. To make the plot easier to
read, we group the blocks by their majority party and place the blocks
with higher cross-party connection probabilities closer to the boundary
between the two parties.

``` r
# The first 586 blogs are liberal and the other 638 are conservative
party <- rep(c("liberal", "conservative"), times = c(586, 638))
party_count <- table(block_id(hist_polblog), party)
is_conserv <- party_count[, "conservative"] >= party_count[, "liberal"]
conserv_ind <- unname(which(is_conserv))
liberal_ind <- unname(which(!is_conserv))

# Connection probabilities between conservative and liberal blocks
theta_polblog <- coef(hist_polblog, type = "prob")
theta_cross <- theta_polblog[conserv_ind, liberal_ind]

ind <- c(conserv_ind[order(rowSums(theta_cross))],
         liberal_ind[order(colSums(theta_cross), decreasing = TRUE)])
```

#### Heatmap

`plot()` draws a heatmap of the estimated graphon using
`lattice::levelplot()`. The argument `idx_order` specifies the order of
the blocks, and `col.regions` specifies the color palette.

``` r
print(ind) 
#>  [1] 14 12 10  7 16  4  5  8  2  1  3  6 15  9 11 13 17
# Order the blocks by ind
plot(hist_polblog, idx_order = ind)
```

<img src="man/figures/README-example2-1.png" alt="" width="100%" />

``` r

# Change the color palette
library(RColorBrewer)
plot(hist_polblog,  idx_order = ind, col.regions = brewer.pal(9, "Greys"))
```

<img src="man/figures/README-example2-2.png" alt="" width="100%" />

With `type = "prob"`, the heatmap displays the estimated block
probabilities instead of the normalized graphon estimate. Setting
`prob = TRUE` prints the probabilities on the blocks.

``` r
plot(hist_polblog, idx_order = ind, type = "prob", prob= TRUE, prob.col = "blue",
     col.regions = colorRampPalette(colors=c("#FFFFFF","#000000"))(200))
```

<img src="man/figures/README-example3-1.png" alt="" width="100%" />

### Multilayer network histogram

`multinethist()` estimates layer-specific graphons using one vertex
partition shared by all layers. We use the first two layers of
`IndianVil`, a socio-economic network with 12 layers.

``` r
data(IndianVil)
set.seed(42)
hist_indianvil <- multinethist(IndianVil[, , 1:2])
plot(hist_indianvil)
```

<img src="man/figures/README-multinethist_example-1.png" alt="" width="100%" /><img src="man/figures/README-multinethist_example-2.png" alt="" width="100%" />

`fitted()` extracts a submatrix of the fitted graphon from one or more
layers.

``` r
fitted(hist_indianvil, set1 = 1:10, set2 = 1:10, layer = 1)
#>         [,1]   [,2]   [,3]   [,4]   [,5]   [,6]   [,7]   [,8]   [,9]  [,10]
#>  [1,] 0.0000 0.0000 0.2772 0.0000 0.3696 0.3696 4.0656 0.3696 0.3696 0.0924
#>  [2,] 0.0000 0.0000 0.2772 0.0000 0.3696 0.3696 4.0656 0.3696 0.3696 0.0924
#>  [3,] 0.2772 0.2772 6.7375 1.1088 3.0492 3.0492 0.0000 3.0492 3.0492 2.7720
#>  [4,] 0.0000 0.0000 1.1088 9.0475 0.6468 0.6468 1.4784 0.6468 0.6468 0.0000
#>  [5,] 0.3696 0.3696 3.0492 0.6468 6.3525 6.3525 0.5544 6.3525 6.3525 0.0924
#>  [6,] 0.3696 0.3696 3.0492 0.6468 6.3525 6.3525 0.5544 6.3525 6.3525 0.0924
#>  [7,] 4.0656 4.0656 0.0000 1.4784 0.5544 0.5544 5.9675 0.5544 0.5544 0.0000
#>  [8,] 0.3696 0.3696 3.0492 0.6468 6.3525 6.3525 0.5544 6.3525 6.3525 0.0924
#>  [9,] 0.3696 0.3696 3.0492 0.6468 6.3525 6.3525 0.5544 6.3525 6.3525 0.0924
#> [10,] 0.0924 0.0924 2.7720 0.0000 0.0924 0.0924 0.0000 0.0924 0.0924 0.0000
```

### Network topology summary

`netsummary_plot()` draws the network summary plot of Maugis et al.
(2017), which displays the normalized counts of 2-stars and cycles in
subsampled networks. We apply it to `polblog`, first with a
user-specified subsample size and then with automatically selected
sizes.

``` r
set.seed(42)
#User-specified subsample size.
netsummary_plot(polblog, max_cycle_order = 7, subsample_sizes = 150)
#> Use n_rep = 697
```

<img src="man/figures/README-example4-1.png" alt="" width="100%" />

``` r
#Auto-selected subsample size.
netsummary_plot(polblog, max_cycle_order = 7)
#> Use n_rep = 697
```

<img src="man/figures/README-example4-2.png" alt="" width="100%" />

## References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-gao2015Rate" class="csl-entry">

Gao, Chao, Yu Lu, and Harrison H. Zhou. 2015. “Rate-Optimal Graphon
Estimation.” *The Annals of Statistics* 43 (6): 2624–52.
<https://doi.org/10.1214/15-AOS1354>.

</div>

<div id="ref-maugis2017Topology" class="csl-entry">

Maugis, Pierre-André G., Sofia C. Olhede, and Patrick J. Wolfe. 2017.
“Topology Reveals Universal Features for Network Comparison.”
*arXiv:1705.05677*, May. <https://arxiv.org/abs/1705.05677>.

</div>

<div id="ref-olhede2014Network" class="csl-entry">

Olhede, Sofia C., and Patrick J. Wolfe. 2014. “Network Histograms and
Universality of Blockmodel Approximation.” *Proceedings of the National
Academy of Sciences* 111 (41): 14722–27.
<https://doi.org/10.1073/pnas.1400374111>.

</div>

<div id="ref-song2026Graph" class="csl-entry">

Song, Youngseok, and Sofia C. Olhede. 2026. “Joint Estimation of Sparse
Multilayer Networks via Graph Limits.” In *Journal of Complex Networks*.
<https://doi.org/10.1093/comnet/cnag042>.

</div>

<div id="ref-wolfe2013Nonparametric" class="csl-entry">

Wolfe, Patrick J., and Sofia C. Olhede. 2013. “Nonparametric Graphon
Estimation.” *arXiv:1309.5936*, September.
<https://arxiv.org/abs/1309.5936>.

</div>

</div>
