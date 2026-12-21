#' Transition matrices of the running examples of the book
#'
#' A named list: `visibility` (sunny and dusty days), `machine`, `commute`
#' (metro, car, bus), `corridor`, `robot` (the cleaning robot in nine halls),
#' `dates` (ripening, two absorbing states) and `stray_cat` (seven spots).
#'
#' @format A list of seven matrices with named states.
#' @examples
#' names(book_chains)
#' book_chains$commute
#' @export
book_chains <- local({
  halls <- LETTERS[1:9]                        # A B C / D E F / G H I
  doors <- matrix(c("A","B", "B","C", "D","E", "E","F", "G","H", "H","I",
                    "A","D", "D","G", "B","E", "E","H", "C","F", "F","I"),
                  ncol = 2, byrow = TRUE)
  adj <- matrix(0, 9, 9, dimnames = list(halls, halls))
  adj[doors] <- 1
  adj[doors[, 2:1]] <- 1                       # a door works both ways

  cat_spots <- c("C", "A", "F", "B", "W", "T", "M")
  stray <- matrix(0, 7, 7, dimnames = list(cat_spots, cat_spots))
  stray["C", c("C", "A", "T")] <- c(0.2, 0.5, 0.3)
  stray["A", c("C", "F")] <- 0.5
  stray["F", c("B", "W")] <- c(0.6, 0.4)
  stray[c("B", "W"), "F"] <- 1
  stray["T", c("T", "M")] <- c(0.6, 0.4)
  stray["M", c("T", "M")] <- c(0.8, 0.2)

  list(
  visibility = matrix(c(
      0.7, 0.3,
      0.4, 0.6),
    nrow = 2, byrow = TRUE, dimnames = list(c("S", "R"), c("S", "R"))),
  machine = matrix(c(
      0.9, 0.1,
      0.6, 0.4),
    nrow = 2, byrow = TRUE, dimnames = list(c("W", "F"), c("W", "F"))),
  commute = matrix(c(
      0.80, 0.15, 0.05,
      0.20, 0.75, 0.05,
      0.30, 0.20, 0.50),
    nrow = 3, byrow = TRUE, dimnames = list(c("M", "C", "B"), c("M", "C", "B"))),
  corridor = matrix(c(
      0, 1, 0,
      0.5, 0, 0.5,
      0, 1, 0),
    nrow = 3, byrow = TRUE, dimnames = list(c("A", "B", "C"), c("A", "B", "C"))),
  robot = adj / rowSums(adj),
  dates = matrix(c(
      0.90, 0.09, 0, 0, 0.01,
      0, 0.75, 0.23, 0, 0.02,
      0, 0, 0.60, 0.35, 0.05,
      0, 0, 0, 1, 0,
      0, 0, 0, 0, 1),
    nrow = 5, byrow = TRUE, dimnames = list(c("K", "H", "R", "T", "L"), c("K", "H", "R", "T", "L"))),
  stray_cat = stray
  )
})
