##' Hybrid Network histogram estimation
##'
##' Estimating hybrid network histogram for single-layer networks and returning the indices of partitions.
##'
##' @param A An adjacency matrix or graph object. Accepted formats: a `matrix`, sparse `dgCMatrix`, `igraph` object, or `network` object. It must be an undirected and simple graph. Edge weights of an `igraph` object are ignored. An edge list is also accepted, as described in [nethist()].
##' @param h A bandwidth parameter. If `NA`, the bandwidth is selected by Olhede and Wolfe (2014). If specified, the user-supplied value is used.
##' @param method Type of loss function for network histogram. Must be one of `LSE` (default) or `PLL` for single-layer hybrid network histogram. See Details.
##' @param control A control object from \code{\link{nethist_control}}. Governs
##'   \code{max_itr}, \code{greedy_swap_rule}, \code{greedy_stop_threshold},
##'   and \code{verbose}.
##' @param ... Currently unused.
##' @returns A list of class `c("hnethist", "nethist", "network_histogram")`
##'   (see \link{network_histogram-class}) with the following fields:
##'
##' \itemize{
##' \item `cluster` an integer vector of length n with vertex-level block assignments from the initial nethist fit.
##' \item `thetahat` a k-by-k probability matrix of the selected hybrid model, where k is the number of nethist blocks.
##' \item `rho_hat` estimated sparsity parameter from the initial nethist fit.
##' \item `normalized_LL` normalized log-likelihood of the selected model, divided by the number of edges.
##' \item `MSE` mean squared error of the selected model.
##' \item `method` loss function used (`"LSE"` or `"PLL"`).
##' \item `h` bandwidth used for the initial nethist fit.
##' \item `blockcluster` a `kmeans` object describing how the k-by-k blocks were merged into `s` shapes.
##' \item `BIC` BIC value of the selected model.
##' \item `s` number of distinct shapes in the selected model.
##' \item `details` list of all candidate models, one entry per number of shapes from 1 up to the maximum considered, each containing `s`, `blockcluster`, `thetahat`, `MSE`, `normalized_LL`, and `BIC`.
##' \item `initial` the nethist object used as the starting point for block clustering.
##' }
##' @usage hnethist(A, h = NA, method = "LSE", control = nethist_control(), ...)
##' @details {
##' Among the outputs, the best model is selected based on the BIC criterion.
##'
##' The original reference provided theoretical guarantees for LSE, but we also allow PLL for the initial nethist fit. The block clustering and model selection steps are performed on the LSE loss regardless of the initial method, as the theoretical results pertain to LSE.
##'
##' Both stages are stochastic. The initial [nethist()] fit uses a greedy
##' search that swaps randomly chosen vertex pairs, and the merging step calls
##' [stats::kmeans()], which draws its starting centres at random. Neither
##' stage seeds itself, so both consume the global random number stream and the
##' selected number of shapes `s` depends on its state. Call [set.seed()]
##' immediately before the fit to make results reproducible, and expect
##' different seeds to give somewhat different values of `s`.
##' }
##' @examples
##' \donttest{
##' set.seed(42)
##' data(polblog)
##' hfit <- hnethist(polblog)
##' hfit
##' plot(hfit)
##' }
##' @references Verdeyme, A. & Olhede, S. C. (2024). Hybrid of Node and Link Communities for Graphon Estimation. arXiv:2401.05088
##' @rdname hnethist
##' @export
hnethist <- function(A, h = NA,
                     method = "LSE",
                     control = nethist_control(), ...) {
  UseMethod("hnethist")
}

##' @exportS3Method
hnethist.igraph <- function(A, h = NA,
                            method = "LSE",
                            control = nethist_control(), ...) {
  A <- .igraph_to_adj(A)
  return(hnethist.default(A, h = h, method = method, control = control, ...))
}

##' @exportS3Method
hnethist.matrix <- function(A, h = NA,
                            method = "LSE",
                            control = nethist_control(), ...) {
  if (.is_edge_list(A)) A <- .edge_list_to_adj(A)
  return(hnethist.default(A, h = h, method = method, control = control, ...))
}

##' @exportS3Method
hnethist.data.frame <- function(A, h = NA,
                                method = "LSE",
                                control = nethist_control(), ...) {
  A <- .edge_list_to_adj(A)
  return(hnethist.default(A, h = h, method = method, control = control, ...))
}

##' @exportS3Method
hnethist.dgCMatrix <- function(A, h = NA,
                               method = "LSE",
                               control = nethist_control(), ...) {
  A <- as.matrix(A)
  return(hnethist.default(A, h = h, method = method, control = control, ...))
}

##' @exportS3Method
hnethist.combined_networks <- function(A, h = NA,
                                       method = "LSE",
                                       control = nethist_control(), ...) {
  stop("A is a combined_networks (multilayer) object. ",
       "hnethist() supports single-layer networks only.")
}

##' @exportS3Method
hnethist.network <- function(A, h = NA,
                             method = "LSE",
                             control = nethist_control(), ...) {
  A <- as.matrix(A, matrix.type = "adjacency")
  return(hnethist.default(A, h = h, method = method, control = control, ...))
}

##' @exportS3Method
hnethist.default <- function(A, h = NA,
                             method = "LSE",
                             control = nethist_control(), ...) {
  if (!is.matrix(A)) {
    stop("A must be a matrix, dgCMatrix, igraph, or network object.")
  }
  control <- .resolve_control(control, list(...))
  result <- list()

  result$initial <- nethist(A, h = h, method = method, control = control)
  n <- nrow(A)
  k <- length(unique(result$initial$cluster))
  # in case lots of duplicated values in thetahat
  s_max <- min(k * (k + 1) / 2.0,
              length(unique(
                result$initial$thetahat[
                  upper.tri(result$initial$thetahat, diag = TRUE)])))
  result$details <- vector(mode = "list", length = s_max)

  # Model selection
  for (ss in s_max:1) {
    result$details[[ss]]$n          <- n
    result$details[[ss]]$s          <- ss
    result$details[[ss]]$blockcluster <- hnethist_kmeans(result$initial,
                                                         centers = ss)
    result$details[[ss]]$thetahat    <- hnethist_smoothing(
                                          result$details[[ss]]$blockcluster, k)
    result$details[[ss]]$MSE        <- hnethist_LSE(
                                         result$details[[ss]]$thetahat,
                                         result$initial$cluster, A)
    ll <- hnethist_LL(result$details[[ss]]$thetahat,
                      result$initial$cluster, A)
    result$details[[ss]]$normalized_LL <- ll / (sum(A) / 2)
    result$details[[ss]]$BIC        <- hnethist_BIC(result$details[[ss]], ll)
  }

  # Select the best model by minimum BIC
  BICs <- sapply(result$details, function(x) x$BIC)
  best <- result$details[[which.min(BICs)]]

  return(structure(
    list(
      # nethist-compatible fields (enables S3 method inheritance)
      cluster       = result$initial$cluster,
      thetahat      = best$thetahat,
      rho_hat       = result$initial$rho_hat,
      normalized_LL = best$normalized_LL,
      MSE           = best$MSE,
      method        = result$initial$method,
      h             = result$initial$h,
      # hnethist-specific fields
      blockcluster  = best$blockcluster,
      BIC           = best$BIC,
      s             = best$s,
      details       = result$details,
      initial       = result$initial
    ),
    class = c("hnethist", "nethist", "network_histogram")
  ))
}
