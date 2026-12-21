test_that("all book chains are valid", {
  expect_length(book_chains, 7)
  for (P in book_chains) expect_no_error(check_P(P))
})

test_that("check_P explains bad matrices", {
  expect_error(check_P(matrix(c(0.5, 0.5, 0.2, 0.2), 2, byrow = TRUE)), "sum to 1")
  expect_error(check_P(matrix(1, 1, 2)), "square")
  expect_error(check_P(matrix(c(1.5, -0.5, 0, 1), 2, byrow = TRUE)), "negative")
})

test_that("dist_at gives the numbers of chapter 2", {
  P <- book_chains$visibility
  expect_equal(unname(dist_at(P, c(0, 1), 2)["2", ]), c(0.52, 0.48))
  expect_equal(unname(dist_at(P, "R", 2)), unname(dist_at(P, c(S = 0, R = 1), 2)))
  expect_equal(nrow(dist_at(P, "S", 0)), 1)
})

test_that("markovchain objects are accepted", {
  skip_if_not_installed("markovchain")
  mc <- methods::new(methods::getClass("markovchain", where = asNamespace("markovchain")),
                     states = c("S", "R"), transitionMatrix = book_chains$visibility)
  expect_equal(check_P(mc), book_chains$visibility)
})

test_that("sim_chain stays on the graph", {
  set.seed(1)
  path <- sim_chain(book_chains$corridor, "A", 50)
  expect_length(path, 51)
  expect_true(all(book_chains$corridor[cbind(head(path, -1), tail(path, -1))] > 0))
})

test_that("seeds reproduce the numbers printed in chapter 5", {
  p <- c(0.25, 0.25, 0.5)
  set.seed(1)
  expect_equal(extinct_prob(2000, 1, p, 30), 0.5015)
  set.seed(5)
  expect_equal(extinct_prob(2000, 1, c(0.2, 0.2, 0.6), 20), 0.3355)
})

test_that("extinction_q", {
  expect_equal(extinction_q(c(0.25, 0.25, 0.5)), 0.5)
  expect_equal(extinction_q(c(0.25, 0.40, 0.35)), 5 / 7)
  expect_equal(extinction_q(c(0.4, 0.4, 0.2)), 1)      # subcritical
  expect_equal(extinction_q(c(0.3, 0.4, 0.3)), 1)      # critical
  expect_equal(extinction_q(c(0, 1)), 0)
  expect_equal(extinction_q(c(0, 0.5, 0.5)), 0)
  expect_equal(extinction_q(c(0.499, 0, 0.501)), 0.499 / 0.501)   # q above 0.99
  expect_equal(extinction_q(dpois(0:15, 1.4)), 0.4890, tolerance = 1e-4)
})

test_that("sim_poisson", {
  set.seed(1)
  x <- sim_poisson(4, 1000)
  expect_false(is.unsorted(x))
  expect_true(all(x > 0 & x <= 1000))
  expect_equal(length(x) / 1000, 4, tolerance = 0.05)
  expect_length(sim_poisson(1, 0), 0)
})

test_that("bd_stationary gives the pumps of chapter 6", {
  expect_equal(unname(round(bd_stationary(c(0.3, 0.2, 0.1), rep(0.5, 3)), 4)),
               c(0.5297, 0.3178, 0.1271, 0.0254))
})
