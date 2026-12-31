# Tests for the handling of edge weights.
#
# Edge weights of igraph objects are ignored, whichever default
# igraph::as_adjacency_matrix() uses. Weighted matrices are rejected.

# -- Fixtures ----------------------------------------------------------------
set.seed(42)
n_v <- 40L
h_v <- 10L
g_binary <- igraph::sample_gnp(n_v, 0.3, directed = FALSE)
g_weighted <- igraph::set_edge_attr(
  g_binary, "weight",
  value = rep_len(c(0, 0.5, 3), igraph::ecount(g_binary))
)
A_binary <- igraph::as_adjacency_matrix(g_binary, sparse = FALSE)
A_weighted <- 2 * A_binary

fit_seeded <- function(fit_fun, x) {
  return(withr::with_seed(42, suppressMessages(fit_fun(x, h = h_v))))
}

# -- Weighted igraph objects --------------------------------------------------

test_that(".igraph_to_adj() ignores weights and keeps the input unchanged", {
  expect_identical(.igraph_to_adj(g_weighted), A_binary)
  expect_identical(.igraph_to_adj(g_binary), A_binary)
  expect_true("weight" %in% igraph::edge_attr_names(g_weighted))
})

test_that(".igraph_to_adj() does not hide multi-edges", {
  g_multi <- igraph::make_graph(c(1, 2, 1, 2, 2, 3), directed = FALSE)
  g_multi <- igraph::set_edge_attr(g_multi, "weight", value = 1)
  expect_equal(max(.igraph_to_adj(g_multi)), 2)
})

test_that("weighted and unweighted igraph objects give identical fits", {
  for (fit_fun in list(nethist, multinethist, hnethist)) {
    expect_identical(block_id(fit_seeded(fit_fun, g_weighted)),
                     block_id(fit_seeded(fit_fun, g_binary)))
  }
  expect_identical(
    block_id(fit_seeded(multinethist, list(g_weighted, g_weighted))),
    block_id(fit_seeded(multinethist, list(g_binary, g_binary)))
  )
})

# -- Weighted matrices --------------------------------------------------------

test_that("weighted adjacency matrices are rejected", {
  for (fun in list(nethist, multinethist, hnethist, netsummary_plot)) {
    expect_error(suppressMessages(fun(A_weighted)), "not a simple graph")
  }
})
