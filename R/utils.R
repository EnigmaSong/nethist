#' @noRd

# checking index order vector in plot.nethist is valid or not
.is_valid_order <- function(ind_order, ind_nethist){
  return(setequal(ind_order, ind_nethist) & (length(ind_order)==length(ind_nethist)))
}

# Convert an igraph object to a dense binary adjacency matrix.
# From igraph 3.0.0, as_adjacency_matrix() fills in the "weight" edge attribute
# by default. The argument that turns this off differs between igraph versions,
# so the attribute is dropped instead, which works in all of them.
.igraph_to_adj <- function(g) {
  if ("weight" %in% igraph::edge_attr_names(g)) {
    g <- igraph::delete_edge_attr(g, "weight")
  }
  return(igraph::as_adjacency_matrix(g, sparse = FALSE))
}

# A 2 x 2 matrix is read as an adjacency matrix because it could be either.
.is_edge_list <- function(A) {
  return(ncol(A) == 2L && nrow(A) != 2L)
}

# Convert a two-column edge list of vertex indices to a dense binary adjacency
# matrix. The number of vertices is the largest index, so isolated vertices
# numbered above it cannot be recovered, and the message reports the size used.
.edge_list_to_adj <- function(edges) {
  edges <- unname(as.matrix(edges))
  if (ncol(edges) != 2L || nrow(edges) == 0L) {
    stop("An edge list must have two columns and at least one row.")
  }
  if (!is.numeric(edges) || !all(is.finite(edges)) ||
      any(edges < 1) || any(edges %% 1 != 0)) {
    stop("An edge list must contain vertex indices (integers starting from 1).")
  }
  if (any(edges[, 1] == edges[, 2])) {
    stop("A has self-loops. Network A must be a simple graph (no self-loops).")
  }
  if (anyDuplicated(edges) > 0L) {
    stop("A is not a simple graph. The edge list has repeated rows.")
  }
  n <- max(edges)
  n_isolated <- n - length(unique(as.vector(edges)))
  message("Edge list input: using n = ", n, " vertices (the largest index), ",
          n_isolated, " of them without edges.")
  A <- matrix(0, n, n)
  # Listing an edge in both directions is common for undirected networks
  A[edges] <- 1
  A[edges[, 2:1, drop = FALSE]] <- 1
  return(A)
}
