check_offspring <- function(p) {
  if (!is.numeric(p) || length(p) < 2 || anyNA(p) || any(p < 0) || abs(sum(p) - 1) > 1e-6) {
    stop("p must be c(p0, p1, ...): at least two probabilities, summing to 1.", call. = FALSE)
  }
}

#' Simulate a Galton-Watson process
#'
#' @param Z0 Size of generation 0.
#' @param p Offspring distribution `c(p0, p1, p2, ...)`.
#' @param n Number of generations.
#' @return The generation sizes `Z_0, ..., Z_n`.
#' @examples
#' set.seed(1)
#' gw_path(1, c(0.25, 0.25, 0.5), 10)
#' @export
gw_path <- function(Z0, p, n) {
  check_offspring(p)
  check_steps(n)
  Z <- numeric(n + 1)                     # Z[1] = Z_0, ..., Z[n + 1] = Z_n
  Z[1] <- Z0
  for (t in seq_len(n)) {
    Z[t + 1] <- sum(sample(0:(length(p) - 1), size = Z[t],
                           replace = TRUE, prob = p))
  }
  Z
}

#' Simulated probability of extinction by generation n
#'
#' An estimate from simulation. See [extinction_q()] for the exact probability
#' of eventual extinction.
#'
#' @param N Number of simulated families.
#' @inheritParams gw_path
#' @return The share of the `N` families with `Z_n = 0`.
#' @examples
#' set.seed(1)
#' extinct_prob(200, 1, c(0.25, 0.25, 0.5), 30)
#' @export
extinct_prob <- function(N, Z0, p, n) {
  mean(replicate(N, {
    path <- gw_path(Z0, p, n)
    path[length(path)] == 0
  }))
}

#' Probability of eventual extinction
#'
#' The smallest root in \[0, 1\] of `G(s) = s`, where `G` is the probability
#' generating function of the offspring distribution, for one founder. With
#' `Z0` founders the probability is `extinction_q(p)^Z0`.
#'
#' @inheritParams gw_path
#' @return A number between 0 and 1. It is 1 when the mean number of children
#'   is at most 1, except when every individual has exactly one child.
#' @examples
#' extinction_q(c(0.25, 0.25, 0.5))   # 0.5
#' extinction_q(c(0.4, 0.4, 0.2))     # 1
#' @export
extinction_q <- function(p) {
  check_offspring(p)
  k <- seq_along(p) - 1
  if (p[2] == 1) return(0)
  if (sum(k * p) <= 1 + 1e-12) return(1)
  if (p[1] == 0) return(0)
  G <- function(s) sum(p * s^k)
  slope <- function(s) sum(k[-1] * p[-1] * s^(k[-1] - 1))
  # G(s) - s is convex: positive at 0, lowest where G'(s) = 1, so q lies before.
  low <- stats::uniroot(function(s) slope(s) - 1, c(0, 1), tol = 1e-12)$root
  if (G(low) - low >= 0) return(1)
  stats::uniroot(function(s) G(s) - s, c(0, low), tol = 1e-12)$root
}
