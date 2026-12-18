# ──────────────────────────────────────────────────────────────────────────────
# MoMK
#
# Method-of-moments estimator for (sigma^2, tau^2) using weight matrices
#   W1 = I   =>  E[(y-Xb)'I(y-Xb)]   = sigma^2 * n       + tau^2 * tr(K)
#   W2 = XX^T   =>  E[(y-Xb)'XX^T(y-Xb)]   = sigma^2 * tr(X^TX)   + tau^2 * tr(X^TKX)
#
# Products involving X are computed in a rotated basis Z = Q'X,
# y_new = Q'y, where Q is orthogonal and Q diag(D_Z) Q' = XX^T, so that
# Z'Z = X'X and b'(X'X)^2 b = sum(D_Z * (Zb)^2).
#
# Arguments
#   PIP, mu, omega  : p x L variational parameters
#   sigmasq, tausq  : current variance estimates (returned unchanged if not updated)
#   n               : sample size
#   Z_new           : n x p matrix Z = Q'X.
#   D_Z             : length-n vector of eigenvalues of XX^T (matching the columns of Q).
#   y_new           : length-n vector Q'y.
#   Xty             : length-p vector X'y (= Z'y_new).
#   yty             : scalar y'y
#   diagXtX         : length-p vector diag(X'X) (= colSums(Z^2)).
#   diagXtXsq       : length-p vector diag((X'X)^2) (= crossprod(Z^2, D_Z))
#   trK             : scalar tr(K)
#   trXtX           : scalar tr(X'X)
#   trXtKX          : scalar tr(X'KX).
#   est_sigmasq     : logical
#   est_tausq       : logical
#   verbose         : logical
# ──────────────────────────────────────────────────────────────────────────────
MoMK <- function(PIP, mu, omega, sigmasq, tausq, n,
                 Z_new, D_Z, y_new,          # replaces XtX, XtXsq
                 Xty, yty,
                 diagXtX, diagXtXsq,         # precomputed diagonals
                 trK, trXtX, trXtKX,
                 est_sigmasq, est_tausq, verbose) {

  L <- ncol(mu)

  A <- matrix(c(n,     trK,
                trXtX, trXtKX), 2, 2, byrow = TRUE)

  b  <- rowSums(mu * PIP)
  Zb <- as.numeric(Z_new %*% b)           # n-vector, O(np)

  # b'(X'X)b = ||Zb||^2
  # b'(X'X)^2 b = (Zb)' D_Z (Zb) = sum(D_Z * Zb^2)
  trXtXM   <- sum(Zb^2)
  trXtXsqM <- sum(D_Z * Zb^2)

  for (l in seq_len(L)) {
    bl  <- mu[, l] * PIP[, l]
    sl  <- PIP[, l] * (mu[, l]^2 + 1 / omega[, l])
    Zbl <- as.numeric(Z_new %*% bl)       # n-vector, O(np)

    trXtXM   <- trXtXM   + sum(diagXtX   * sl) - sum(Zbl^2)
    trXtXsqM <- trXtXsqM + sum(diagXtXsq * sl) - sum(D_Z * Zbl^2)
  }

  x0 <- yty       - 2 * sum(b * Xty)              + trXtXM
  # sum(XtXb * Xty) = b'(X'X)(X'y) = (Zb)' D_Z y_new
  x1 <- sum(Xty^2) - 2 * sum(D_Z * Zb * y_new)   + trXtXsqM

  x <- c(x0, x1)

  if (est_tausq) {
    sol <- solve(A, x)
    if (sol[1] > 0 && sol[2] > 0) {
      sigmasq <- sol[1]; tausq <- sol[2]
    } else {
      sigmasq <- x[1] / n; tausq <- 0
    }
    if (verbose) cat(sprintf("Update (sigma^2,tau^2) to (%f,%e)\n", sigmasq, tausq))
  } else if (est_sigmasq) {
    sigmasq <- (x[1] - A[1, 2] * tausq) / n
    if (verbose) cat(sprintf("Update sigma^2 to %f\n", sigmasq))
  }

  list(sigmasq = sigmasq, tausq = tausq)
}


# LSE function
logsumexp <- function(x) {
  m <- max(x)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(x - m)))
}
