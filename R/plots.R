#' Plot the long-run behaviour of a Markov chain
#'
#' With `type = "distribution"`, the probability of each state against time, with
#' dashed lines at the stationary distribution when it is unique. With
#' `type = "share"`, the share of time spent in each state along one simulated
#' path.
#'
#' @inheritParams dist_at
#' @param start A starting state or, for `type = "distribution"`, an initial
#'   distribution.
#' @param type `"distribution"` or `"share"`.
#' @return The plotted matrix (one row per time, one column per state),
#'   invisibly.
#' @examples
#' plot_long_run(book_chains$commute, "B", 30)
#' set.seed(1)
#' plot_long_run(book_chains$commute, "B", 2000, type = "share")
#' @export
plot_long_run <- function(P, start, n, type = c("distribution", "share")) {
  type <- match.arg(type)
  P <- as_P(P)
  check_steps(n)
  if (n < 1) stop("n must be at least 1.", call. = FALSE)
  states <- rownames(P)
  if (type == "distribution") {
    y <- dist_at(P, start, n)
    ylab <- "probability of the state at time n"
  } else {
    path <- sim_chain(P, start, n)
    visits <- outer(path, states, "==")
    y <- apply(visits, 2, cumsum) / seq_along(path)
    dimnames(y) <- list(as.character(0:n), states)
    ylab <- "share of time in the state up to time n"
  }
  col <- grDevices::hcl.colors(ncol(y), "Dark 3")
  graphics::matplot(0:n, y, type = "l", lty = 1, lwd = 2, col = col,
                    ylim = c(0, 1), xlab = "n", ylab = ylab)
  limit <- tryCatch(balance_equations(P)$pi, error = function(e) NULL)
  if (!is.null(limit)) graphics::abline(h = limit, lty = 2, col = col)
  graphics::legend("topright", legend = states, col = col, lwd = 2, bty = "n",
                   ncol = min(length(states), 5))
  invisible(y)
}

#' The extinction ladder
#'
#' Computes `q_1 = G(0)`, `q_2 = G(q_1)`, ..., `q_n`, where `q_n` is the
#' probability that the line of one founder is extinct by generation `n`, and
#' draws the cobweb plot.
#'
#' @inheritParams gw_path
#' @param n Number of steps, at least 1.
#' @param plot Draw the cobweb plot?
#' @return The vector `q_1, ..., q_n`.
#' @examples
#' extinction_ladder(c(0.4, 0.1, 0.5), 8)
#' @export
extinction_ladder <- function(p, n, plot = TRUE) {
  check_offspring(p)
  check_steps(n)
  if (n < 1) stop("n must be at least 1.", call. = FALSE)
  k <- seq_along(p) - 1
  G <- function(s) vapply(s, function(x) sum(p * x^k), 0)
  q <- numeric(n)
  last <- 0
  for (t in seq_len(n)) q[t] <- last <- G(last)
  if (plot) {
    s <- seq(0, 1, length.out = 201)
    graphics::plot(s, G(s), type = "l", lwd = 2, xlim = c(0, 1), ylim = c(0, 1),
                   xlab = "s", ylab = "G(s)", asp = 1)
    graphics::abline(0, 1, lty = 2)
    from <- c(0, q[-n])
    graphics::segments(from, c(0, q[-n]), from, q, col = "firebrick")
    graphics::segments(from, q, q, q, col = "firebrick")
    end <- extinction_q(p)
    graphics::points(end, end, pch = 19)
    graphics::text(end, end, paste("q =", fmt(signif(end, 4))), pos = 4, xpd = NA)
  }
  stats::setNames(q, seq_len(n))
}
