#' Flag variants whose marginal PIP changed substantially since the
#' previous iteration
#'
#' @param PIP matrix of PIPs
#' @param PIP_prev matrix of prev PIPs
#' @param threshold minimum absolute change in marginal PIP to flag
#' @param variant_names optional vector of variant names, same length/order as nrow(PIP)
#'
#' @returns A list with changed_idx, changed_variants, and marginal_diff
#' @export
#'
#' @examples
#' set.seed(123)
#' tree <- ape::rcoal(500)
#' e <- tree$edge
#' S <- matrix(FALSE, max(e), 100)
#' for (i in seq_len(nrow(e)))
#'   S[e[i, 2], ] <- xor(S[e[i, 1], ], runif(100) < (1 - exp(-tree$edge.length[i])) / 2)
#' X <- S[1:500, ] * 1
#' rownames(X) <- tree$tip.label
#' X <- X[, apply(X, 2, var) > 0]
#' K <- ape::vcv.phylo(tree)
#' y <- 0.9 * rowSums(X[, 1:8]) + drop(crossprod(chol(0.3 * K + diag(500)), rnorm(500)))
#' fit <- susieK(data = list(X = X, y = y, tree = tree), L = 10, phylo = TRUE)
#' check <- check_pip_changes_marginal(fit$PIP, fit$PIP_prev)
check_pip_changes_marginal <- function(PIP, PIP_prev, threshold = 1e-4, variant_names = NULL) {
  marginal_diff <- (1 - apply(1 - PIP, 1, prod)) - (1 - apply(1 - PIP_prev, 1, prod))
  idx <- which(abs(marginal_diff) > threshold)

  list(
    changed_idx      = idx,
    changed_variants = if (!is.null(variant_names)) variant_names[idx] else idx,
    marginal_diff    = marginal_diff
  )
}

#' Flag variants whose PIP changed substantially in any of the L effects
#' since the previous iteration
#'
#' @param PIP matrix of PIPs
#' @param PIP_prev matrix of prev PIPs
#' @param threshold minimum absolute change, in any single effect, to flag
#' @param variant_names optional vector of variant names, same length/order as nrow(PIP)
#'
#' @returns A list with changed_idx, changed_variants, and per_effect_diff
#' @export
#'
#' @examples
#' set.seed(123)
#' tree <- ape::rcoal(500)
#' e <- tree$edge
#' S <- matrix(FALSE, max(e), 100)
#' for (i in seq_len(nrow(e)))
#'   S[e[i, 2], ] <- xor(S[e[i, 1], ], runif(100) < (1 - exp(-tree$edge.length[i])) / 2)
#' X <- S[1:500, ] * 1
#' rownames(X) <- tree$tip.label
#' X <- X[, apply(X, 2, var) > 0]
#' K <- ape::vcv.phylo(tree)
#' y <- 0.9 * rowSums(X[, 1:8]) + drop(crossprod(chol(0.3 * K + diag(500)), rnorm(500)))
#' fit <- susieK(data = list(X = X, y = y, tree = tree), L = 10, phylo = TRUE)
#' check <- check_pip_changes_per_effect(fit$PIP, fit$PIP_prev)
check_pip_changes_per_effect <- function(PIP, PIP_prev, threshold = 1e-4, variant_names = NULL) {
  per_effect_diff <- PIP_prev - PIP
  idx <- which(rowSums(abs(per_effect_diff) > threshold) > 0)

  list(
    changed_idx      = idx,
    changed_variants = if (!is.null(variant_names)) variant_names[idx] else idx,
    per_effect_diff  = per_effect_diff
  )
}
