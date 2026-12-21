fmt <- function(x) as.character(signif(x, 6))

# "0.7 h(S) + h(R)": the non-zero terms of one row of P.
rhs <- function(coef, states, symbol) {
  keep <- coef != 0
  if (!any(keep)) return("0")
  num <- ifelse(coef[keep] == 1, "", paste0(vapply(coef[keep], fmt, ""), " "))
  paste0(num, symbol, "(", states[keep], ")", collapse = " + ")
}

#' Table of Bayes' rule
#'
#' @param prior Prior probabilities of hypotheses that partition the sample
#'   space. Names are used as labels.
#' @param likelihood `P(A | B_i)`, the probability of the observed event under
#'   each hypothesis, in the same order.
#' @return A data frame with one row per hypothesis and a total row. The total
#'   of the `joint` column is `P(A)`.
#' @examples
#' bayes_table(c(item = 0.02, clean = 0.98), c(0.90, 0.05))
#' @export
bayes_table <- function(prior, likelihood) {
  if (length(prior) != length(likelihood) || length(prior) < 2) {
    stop("prior and likelihood must have the same length, at least 2.", call. = FALSE)
  }
  if (anyNA(prior) || any(prior < 0) || abs(sum(prior) - 1) > 1e-8) {
    stop("prior must be probabilities summing to 1.", call. = FALSE)
  }
  if (anyNA(likelihood) || any(likelihood < 0 | likelihood > 1)) {
    stop("likelihood must be probabilities.", call. = FALSE)
  }
  if (!is.null(names(prior)) && !is.null(names(likelihood))) {
    if (!setequal(names(prior), names(likelihood))) {
      stop("Names of prior and likelihood differ.", call. = FALSE)
    }
    likelihood <- likelihood[names(prior)]
  }
  label <- if (is.null(names(prior))) as.character(seq_along(prior)) else names(prior)
  joint <- unname(prior * likelihood)
  evidence <- sum(joint)
  if (evidence == 0) stop("The observed event has probability 0.", call. = FALSE)
  data.frame(hypothesis = c(label, "Total"),
             prior = c(unname(prior), 1),
             likelihood = c(unname(likelihood), NA),
             joint = c(joint, evidence),
             posterior = c(joint / evidence, 1))
}

#' Balance equations and stationary distribution
#'
#' Writes the equations `pi = pi P` with the condition that the shares sum to 1,
#' then solves them.
#'
#' @inheritParams dist_at
#' @return An object of class `balance_equations`: a list with the `equations`
#'   (text) and the stationary distribution `pi`. An error is raised if the
#'   stationary distribution is not unique.
#' @examples
#' balance_equations(book_chains$visibility)
#' @export
balance_equations <- function(P) {
  P <- as_P(P)
  states <- rownames(P)
  k <- nrow(P)
  A <- t(P) - diag(k)
  if (qr(A, tol = 1e-10)$rank < k - 1) {
    stop("The stationary distribution is not unique: the chain has more than ",
         "one closed class.", call. = FALSE)
  }
  eq <- vapply(seq_len(k), function(j) {
    paste0("pi(", states[j], ") = ", rhs(P[, j], states, "pi"))
  }, "")
  A[k, ] <- 1      # one balance equation is redundant: replace it by the total
  value <- solve(A, c(rep(0, k - 1), 1))
  value[abs(value) < 1e-12] <- 0
  structure(list(equations = c(eq, paste0(paste0("pi(", states, ")", collapse = " + "), " = 1")),
                 pi = stats::setNames(value, states)),
            class = "balance_equations")
}

#' @export
print.balance_equations <- function(x, ...) {
  cat("Balance equations:\n", paste0("  ", x$equations, "\n"), "Solution:\n", sep = "")
  print(x$pi, ...)
  invisible(x)
}

#' First-passage probabilities by the table method
#'
#' Fills the table `f(1) = p_ij`, `f(n) = sum over k != j of p_ik f(n-1)_kj`,
#' for every starting state.
#'
#' @inheritParams dist_at
#' @param from Starting state, by name or number.
#' @param to Target state, by name or number.
#' @param n Number of steps, at least 1.
#' @return A data frame with one row per step `n`, one column per starting state
#'   giving the probability of a first visit to `to` at time `n`, and `total`,
#'   the running sum for `from`.
#' @examples
#' first_passage_table(book_chains$visibility, "S", "R", 4)
#' @export
first_passage_table <- function(P, from, to, n) {
  P <- as_P(P)
  check_steps(n)
  if (n < 1) stop("n must be at least 1.", call. = FALSE)
  states <- rownames(P)
  i <- state_index(from, states)
  j <- state_index(to, states)
  f <- matrix(0, n, nrow(P), dimnames = list(NULL, states))
  f[1, ] <- P[, j]
  avoid <- P
  avoid[, j] <- 0                  # the sum runs over k != j
  for (t in seq_len(n)[-1]) f[t, ] <- avoid %*% f[t - 1, ]
  data.frame(n = seq_len(n), f, total = cumsum(f[, i]), check.names = FALSE)
}

#' First-step analysis
#'
#' Writes and solves the first-step equations for reaching a set of target
#' states: the probability `u(i)` of ever reaching it, or the mean number of
#' steps `h(i)`.
#'
#' @inheritParams dist_at
#' @param target One or more target states, by name or number.
#' @param what `"prob"` for hitting (or absorption) probabilities, `"time"` for
#'   mean times.
#' @return An object of class `first_step`: a list with the `equations` (text),
#'   the `values` (one per state) and, for the mean time to a single state,
#'   `return_time`, the mean return time to it. A mean time is `Inf` from a
#'   state where the target may never be reached.
#' @examples
#' first_step(book_chains$corridor, "C", "time")
#' first_step(book_chains$dates, "T", "prob")
#' @export
first_step <- function(P, target, what = c("prob", "time")) {
  what <- match.arg(what)
  P <- as_P(P)
  states <- rownames(P)
  k <- nrow(P)
  if (length(target) < 1) stop("Give at least one target state.", call. = FALSE)
  a <- seq_len(k) %in% vapply(target, state_index, 1L, states = states)

  # States from which a set can be reached without passing through the target.
  reaches <- function(set) {
    repeat {
      more <- set | (!a & as.vector((P > 0) %*% set) > 0)
      if (identical(more, set)) return(set)
      set <- more
    }
  }
  zero <- !reaches(a)                       # u = 0
  sure <- !reaches(zero)                    # u = 1
  name <- paste(states[a], collapse = ", ")
  sym <- if (what == "prob") "u" else "h"
  value <- numeric(k)
  value[a] <- if (what == "prob") 1 else 0

  if (what == "prob") {
    value[sure] <- 1
    free <- !zero & !sure
    fixed <- ifelse(zero, paste0("0   (", name, " cannot be reached)"), "1")
    add <- as.vector(P %*% value)           # one step into a state with u = 1
  } else {
    free <- sure & !a
    value[!sure] <- Inf
    fixed <- ifelse(sure, "0", paste0("Inf   (", name, " may never be reached)"))
    add <- rep(1, k)
  }
  if (any(free)) {
    Q <- P[free, free, drop = FALSE]
    value[free] <- solve(diag(sum(free)) - Q, add[free])
  }

  eq <- vapply(seq_len(k), function(i) {
    left <- paste0(sym, "(", states[i], ") = ")
    if (!free[i]) return(paste0(left, if (a[i] && what == "prob") "1" else fixed[i]))
    paste0(left, if (what == "time") "1 + ", rhs(P[i, ], states, sym))
  }, "")

  out <- list(what = what, target = states[a], equations = eq,
              values = stats::setNames(value, states))
  if (what == "time" && sum(a) == 1) {
    row <- P[a, ]
    out$return_time <- 1 + sum(row[row > 0] * value[row > 0])
  }
  structure(out, class = "first_step")
}

#' @export
print.first_step <- function(x, ...) {
  title <- if (x$what == "prob") "Probability of reaching " else "Mean number of steps to reach "
  cat(title, paste(x$target, collapse = ", "), "\nFirst-step equations:\n",
      paste0("  ", x$equations, "\n"), "Solution:\n", sep = "")
  print(x$values, ...)
  if (!is.null(x$return_time)) {
    cat("Mean return time to ", x$target, ": ", fmt(x$return_time), "\n", sep = "")
  }
  invisible(x)
}
