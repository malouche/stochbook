#' Simulate the arrival times of a renewal process
#'
#' @param rgap A function of one argument `k` returning `k` independent gaps,
#'   such as `function(k) runif(k, 4, 20)`. Gaps must be positive.
#' @inheritParams sim_poisson
#' @return The arrival times in `(0, t_max]`.
#' @examples
#' set.seed(1)
#' sim_renewal(function(k) runif(k, 4, 20), t_max = 120)
#' @export
sim_renewal <- function(rgap, t_max) {
  if (!is.function(rgap)) stop("rgap must be a function, such as function(k) rexp(k, 2).", call. = FALSE)
  if (length(t_max) != 1 || !is.finite(t_max) || t_max < 0) stop("t_max must be 0 or more.", call. = FALSE)
  one_gap <- function() {
    g <- rgap(1)
    if (length(g) != 1 || !is.finite(g) || g <= 0) stop("rgap must return positive gaps.", call. = FALSE)
    g
  }
  times <- numeric(0)
  clock <- one_gap()
  while (clock <= t_max) {
    times <- c(times, clock)
    clock <- clock + one_gap()
  }
  times
}

#' Are these gaps compatible with a Poisson process?
#'
#' The gaps of a Poisson process are exponential, so their coefficient of
#' variation (standard deviation over mean) is 1. This gives the summary and an
#' exponential Q-Q plot. It is a diagnostic, not a test.
#'
#' @param gaps Observed times between successive events.
#' @param plot Draw the Q-Q plot?
#' @return A named vector: `n`, `mean`, `sd`, `cv` and `rate` (1 / mean).
#' @examples
#' check_poisson(c(0.2, 1.1, 6.4, 2.3, 0.6, 9.1, 3.0, 0.4, 1.8, 5.1))
#' @export
check_poisson <- function(gaps, plot = TRUE) {
  if (!is.numeric(gaps) || length(gaps) < 2 || anyNA(gaps) || any(gaps < 0) || mean(gaps) == 0) {
    stop("gaps must be at least two non-negative times.", call. = FALSE)
  }
  m <- mean(gaps)
  s <- stats::sd(gaps)
  if (plot) {
    theory <- stats::qexp(stats::ppoints(length(gaps)), rate = 1 / m)
    graphics::plot(theory, sort(gaps), pch = 19,
                   xlab = "exponential quantiles with the same mean",
                   ylab = "observed gaps")
    graphics::abline(0, 1, lty = 2)
  }
  c(n = length(gaps), mean = m, sd = s, cv = s / m, rate = 1 / m)
}

#' Simulate a path of a finite birth-death chain
#'
#' @inheritParams bd_stationary
#' @param start Starting state, from 0 to `N`.
#' @inheritParams sim_poisson
#' @return A data frame: the state entered at each `time`, starting at time 0.
#'   The path stays in the last state until `t_max`.
#' @examples
#' set.seed(1)
#' path <- sim_birth_death(c(0.3, 0.2, 0.1), c(0.5, 0.5, 0.5), 0, 100)
#' plot(path$time, path$state, type = "s", xlab = "time", ylab = "state")
#' @export
sim_birth_death <- function(lambda, mu, start, t_max) {
  bd_stationary(lambda, mu)        # same checks on the rates
  N <- length(lambda)
  if (length(start) != 1 || !start %in% 0:N) stop("start must be a state from 0 to ", N, ".", call. = FALSE)
  if (length(t_max) != 1 || !is.finite(t_max) || t_max < 0) stop("t_max must be 0 or more.", call. = FALSE)
  up <- c(lambda, 0)               # rates in states 0, ..., N
  down <- c(0, mu)
  time <- 0
  state <- start
  clock <- 0
  now <- start
  repeat {
    total <- up[now + 1] + down[now + 1]
    if (total == 0) break
    clock <- clock + stats::rexp(1, total)
    if (clock > t_max) break
    now <- now + if (stats::runif(1) < up[now + 1] / total) 1 else -1
    time <- c(time, clock)
    state <- c(state, now)
  }
  data.frame(time = time, state = state)
}
