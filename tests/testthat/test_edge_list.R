# Tests for edge list input of nethist() and hnethist().

# -- Fixtures ----------------------------------------------------------------
set.seed(42)
n_v <- 40L
h_v <- 10L
g <- igraph::sample_gnp(n_v, 0.3, directed = FALSE)
A <- igraph::as_adjacency_matrix(g, sparse = FALSE)
edges <- igraph::as_edgelist(g)

fit_seeded <- function(fit_fun, x) {
  return(withr::with_seed(42, suppressMessages(fit_fun(x, h = h_v))))
}

# -- Valid edge lists ---------------------------------------------------------

test_that("edge lists give the same fits as the adjacency matrix", {
  inputs <- list(
    matrix     = edges,
    data_frame = as.data.frame(edges),
    both_ways  = rbind(edges, edges[, 2:1])
  )
  for (fit_fun in list(nethist, hnethist)) {
    ref <- fit_seeded(fit_fun, A)
    for (x in inputs) {
      fit <- fit_seeded(fit_fun, x)
      expect_identical(block_id(fit), block_id(ref))
      expect_identical(coef(fit), coef(ref))
    }
  }
})

test_that("the number of vertices is the largest index", {
  expect_message(A_el <- .edge_list_to_adj(rbind(c(1, 2), c(2, 5), c(1, 5))),
                 "n = 5 vertices .* 2 of them without edges")
  expect_equal(dim(A_el), c(5L, 5L))
  expect_equal(sum(A_el), 6)
})

test_that("make_graph() with n keeps trailing isolated vertices", {
  g_iso <- igraph::make_graph(c(t(edges)), n = n_v + 3L, directed = FALSE)
  expect_length(block_id(fit_seeded(nethist, g_iso)), n_v + 3L)
})

test_that("a 2 x 2 matrix is read as an adjacency matrix", {
  expect_false(.is_edge_list(matrix(c(0, 1, 1, 0), 2, 2)))
  expect_true(.is_edge_list(edges))
})

# -- Invalid edge lists -------------------------------------------------------

test_that("invalid edge lists are rejected", {
  for (fun in list(nethist, hnethist)) {
    expect_error(fun(rbind(edges, c(3, 3))), "self-loops")
    expect_error(fun(rbind(edges, edges[1, ])), "repeated rows")
    expect_error(fun(edges - 1), "starting from 1")
    expect_error(fun(edges + 0.5), "starting from 1")
    expect_error(fun(rbind(edges, c(NA, 1))), "starting from 1")
    expect_error(fun(data.frame(from = c("a", "b"), to = c("b", "c"))),
                 "starting from 1")
    expect_error(fun(data.frame(edges, weight = 1)), "two columns")
  }
})
