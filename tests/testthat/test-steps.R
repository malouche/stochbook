test_that("bayes_table gives the baggage scanner", {
  b <- bayes_table(c(item = 0.02, clean = 0.98), c(0.90, 0.05))
  expect_equal(b$joint[3], 0.067)
  expect_equal(b$posterior[1], 18 / 67)
  expect_equal(bayes_table(c(a = .5, b = .5), c(b = .2, a = .8))$posterior[1], 0.8)
  expect_error(bayes_table(c(0.5, 0.6), c(1, 1)), "summing to 1")
})

test_that("balance_equations", {
  x <- balance_equations(book_chains$visibility)
  expect_equal(unname(x$pi), c(4, 3) / 7)
  expect_equal(x$equations[1], "pi(S) = 0.7 pi(S) + 0.4 pi(R)")
  expect_error(balance_equations(book_chains$stray_cat), "not unique")
  d <- diag(2)
  expect_error(balance_equations(d), "not unique")
  expect_output(print(x), "Balance equations")
})

test_that("first_passage_table gives the table of chapter 4", {
  P <- matrix(c(0.6, 0.4, 0,  0.2, 0.6, 0.2,  0, 0.5, 0.5), 3, byrow = TRUE)
  tab <- first_passage_table(P, 1, 3, 3)
  expect_equal(tab[["1"]], c(0, 0.08, 0.096))
  expect_equal(tab$total, c(0, 0.08, 0.176))
  expect_equal(first_passage_table(book_chains$visibility, "S", "R", 2)$S[2], 0.21)
  expect_equal(nrow(first_passage_table(P, 1, 3, 1)), 1)
})

test_that("first_step: corridor", {
  h <- first_step(book_chains$corridor, "C", "time")
  expect_equal(unname(h$values), c(4, 3, 0))
  expect_equal(h$return_time, 4)
  expect_equal(h$equations[1], "h(A) = 1 + h(B)")
  expect_output(print(h), "Mean return time")
})

test_that("first_step: dock or escalator", {
  P <- book_chains$robot
  for (s in c("C", "I")) { P[s, ] <- 0; P[s, s] <- 1 }
  u <- first_step(P, "I")$values
  expect_equal(unname(u[c("A", "B", "C", "E", "H", "I")]), c(0.4, 0.3, 0, 0.5, 0.7, 1))
  expect_true(all(is.infinite(first_step(P, "I", "time")$values[c("A", "C")])))
  expect_equal(unname(first_step(P, c("C", "I"))$values), rep(1, 9))
})

test_that("first_step agrees with markovchain", {
  skip_if_not_installed("markovchain")
  P <- book_chains$dates
  mc <- methods::new(methods::getClass("markovchain", where = asNamespace("markovchain")),
                     states = rownames(P), transitionMatrix = P)
  h <- first_step(P, c("T", "L"), "time")$values[c("K", "H", "R")]
  expect_equal(unname(h), unname(markovchain::meanAbsorptionTime(mc)))
  u <- first_step(P, "T")$values[c("K", "H", "R")]
  expect_equal(unname(u), unname(markovchain::absorptionProbabilities(mc)[, "T"]))
})
