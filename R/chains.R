# Accepts a matrix or a markovchain object, returns a checked matrix.
as_P <- function(P, tol = 1e-8) {
  if (methods::is(P, "markovchain")) {
    M <- P@transitionMatrix
    P <- if (P@byrow) M else t(M)
  }
  if (!is.matrix(P) || !is.numeric(P)) stop("P must be a numeric matrix.", call. = FALSE)
  if (nrow(P) != ncol(P)) {
    stop("P must be square: it has ", nrow(P), " rows and ", ncol(P), " columns.", call. = FALSE)
  }
  if (anyNA(P)) stop("P contains missing values.", call. = FALSE)
  if (any(P < 0)) stop("P has negative entries.", call. = FALSE)
  rn <- rownames(P)
  cn <- colnames(P)
  if (!is.null(rn) && !is.null(cn) && !identical(rn, cn)) {
    stop("Row names and column names of P differ.", call. = FALSE)
  }
  states <- if (!is.null(rn)) rn else if (!is.null(cn)) cn else as.character(seq_len(nrow(P)))
  if (anyDuplicated(states)) stop("State names of P must be different.", call. = FALSE)
  dimnames(P) <- list(states, states)
  bad <- abs(rowSums(P) - 1) > tol
  if (any(bad)) {
    stop("Rows of P must sum to 1. Check row(s): ",
         paste0(states[bad], " (sum ", signif(rowSums(P)[bad], 6), ")", collapse = ", "),
         call. = FALSE)
  }
  P
}

# Index of a state given by name or by number.
state_index <- function(start, states) {
  if (length(start) != 1) stop("start must be one state.", call. = FALSE)
  i <- if (is.character(start)) match(start, states) else match(start, seq_along(states))
  if (is.na(i)) {
    stop("Unknown state: ", start, ". States are ", paste(states, collapse = ", "), ".",
         call. = FALSE)
  }
  i
}

check_steps <- function(n) {
  if (length(n) != 1 || is.na(n) || n < 0 || n != round(n)) {
    stop("n must be a whole number, 0 or more.", call. = FALSE)
  }
}

#' Check a transition matrix
#'
#' Checks that `P` is square, has no negative entry, has rows summing to 1 and
#' has matching row and column names.
#'
#' @param P A transition matrix or a `markovchain` object.
#' @param tol Tolerance for the row sums.
#' @return The matrix, with state names (`"1"`, `"2"`, ... if it had none),
#'   invisibly. An error explains what is wrong otherwise.
#' @examples
#' check_P(book_chains$visibility)
#' @export
check_P <- function(P, tol = 1e-8) invisible(as_P(P, tol))

#' Distribution of a Markov chain at times 0 to n
#'
#' @param P A transition matrix or a `markovchain` object.
#' @param start A starting state (name or number), or an initial distribution
#'   with one probability per state.
#' @param n Number of steps.
#' @return A matrix with one row per time (`"0"` to `n`) and one column per state.
#' @examples
#' dist_at(book_chains$visibility, c(0, 1), 2)
#' dist_at(book_chains$commute, "C", 5)
#' @export
dist_at <- function(P, start, n) {
  P <- as_P(P)
  check_steps(n)
  states <- rownames(P)
  if (length(start) == 1) {
    a <- replace(numeric(nrow(P)), state_index(start, states), 1)
  } else {
    if (length(start) != nrow(P) || any(start < 0) || abs(sum(start) - 1) > 1e-8) {
      stop("An initial distribution needs one probability per state, summing to 1.",
           call. = FALSE)
    }
    if (!is.null(names(start))) {
      if (!setequal(names(start), states)) stop("Names of start do not match the states.", call. = FALSE)
      start <- start[states]
    }
    a <- unname(start)
  }
  out <- matrix(0, n + 1, nrow(P), dimnames = list(as.character(0:n), states))
  out[1, ] <- a
  for (t in seq_len(n)) out[t + 1, ] <- out[t, ] %*% P
  out
}

#' Simulate one path of a Markov chain
#'
#' @inheritParams dist_at
#' @param start The starting state, by name or number.
#' @return A character vector of length `n + 1`: the states at times 0 to `n`.
#' @examples
#' set.seed(1)
#' sim_chain(book_chains$visibility, "S", 10)
#' @export
sim_chain <- function(P, start, n) {
  P <- as_P(P)
  check_steps(n)
  path <- integer(n + 1)
  path[1] <- state_index(start, rownames(P))
  for (t in seq_len(n)) path[t + 1] <- sample.int(nrow(P), 1, prob = P[path[t], ])
  rownames(P)[path]
}
