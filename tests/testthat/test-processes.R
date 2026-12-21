test_that("plot_long_run returns what it draws", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  y <- plot_long_run(book_chains$commute, "B", 200)
  expect_equal(unname(y["200", ]), unname(balance_equations(book_chains$commute)$pi))
  set.seed(1)
  s <- plot_long_run(book_chains$visibility, "S", 20000, type = "share")
  expect_equal(unname(s[20001, ]), c(4, 3) / 7, tolerance = 0.02)
  # no unique stationary distribution: still plots
  expect_no_error(plot_long_run(book_chains$stray_cat, "C", 10))
})

test_that("extinction_ladder climbs to q", {
  q <- extinction_ladder(c(0.4, 0.1, 0.5), 3, plot = FALSE)
  expect_equal(unname(q), c(0.4, 0.52, 0.5872))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_equal(unname(extinction_ladder(c(0.4, 0.1, 0.5), 200)[200]), 0.8)
  expect_length(extinction_ladder(c(0.4, 0.4, 0.2), 1), 1)
})

test_that("sim_renewal", {
  set.seed(312)
  x <- sim_renewal(function(k) runif(k, 4, 20), 12000)
  expect_equal(12000 / length(x), 12, tolerance = 0.03)
  expect_error(sim_renewal(function(k) 0, 1), "positive")
})

test_that("check_poisson", {
  out <- check_poisson(c(1, 3), plot = FALSE)
  expect_equal(unname(out["mean"]), 2)
  expect_equal(unname(out["cv"]), stats::sd(c(1, 3)) / 2)
  expect_error(check_poisson(1), "at least two")
})

test_that("sim_birth_death", {
  set.seed(1)
  path <- sim_birth_death(c(0.3, 0.2, 0.1), rep(0.5, 3), 0, 50000)
  expect_true(all(abs(diff(path$state)) == 1))
  expect_false(is.unsorted(path$time))
  share <- tapply(diff(c(path$time, 50000)), factor(path$state, 0:3), sum) / 50000
  expect_equal(as.vector(share), unname(bd_stationary(c(0.3, 0.2, 0.1), rep(0.5, 3))),
               tolerance = 0.03)
  expect_equal(nrow(sim_birth_death(0, 1, 0, 10)), 1)
})
