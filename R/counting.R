#' Simulate the arrival times of a Poisson process
#'
#' @param rate Arrivals per unit of time.
#' @param t_max End of the observation window.
#' @return The arrival times in `(0, t_max]`, in increasing order. The vector is
#'   empty if nothing arrives.
#' @examples
#' set.seed(1)
#' sim_poisson(rate = 4, t_max = 3)
#' @export
sim_poisson <- function(rate, t_max) {
  if (length(rate) != 1 || !is.finite(rate) || rate <= 0) stop("rate must be positive.", call. = FALSE)
  if (length(t_max) != 1 || !is.finite(t_max) || t_max < 0) stop("t_max must be 0 or more.", call. = FALSE)
  times <- numeric(0)
  clock <- stats::rexp(1, rate)
  while (clock <= t_max) {
    times <- c(times, clock)
    clock <- clock + stats::rexp(1, rate)
  }
  times
}

#' Long-run shares of a finite birth-death chain
#'
#' @param lambda Birth rates `lambda_0, ..., lambda_(N-1)`.
#' @param mu Death rates `mu_1, ..., mu_N`.
#' @return The long-run share of time in states `0` to `N`.
#' @examples
#' round(bd_stationary(c(0.3, 0.2, 0.1), c(0.5, 0.5, 0.5)), 4)
#' @export
bd_stationary <- function(lambda, mu) {
  if (length(lambda) != length(mu) || length(lambda) < 1) {
    stop("lambda and mu must have the same length.", call. = FALSE)
  }
  if (anyNA(c(lambda, mu)) || any(lambda < 0) || any(mu <= 0)) {
    stop("Birth rates must be 0 or more and death rates positive.", call. = FALSE)
  }
  w <- c(1, cumprod(lambda / mu))
  stats::setNames(w / sum(w), 0:length(lambda))
}
