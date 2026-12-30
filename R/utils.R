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
