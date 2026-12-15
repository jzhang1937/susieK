#' Fit a Sum-of-Single-Effects model (SuSiE) with a user-input similarity matrix
#' K that is used to model residual covariance:
#' Y = X beta + epsilon, epsilon ~ N(0, tau^2 K + sigma^2 I)
#'
#' @param data a list containing a vector of outcomes y, data matrix X, and optionally a tree
#' @param L number of modeled causal effects
#' @param K a similarity matrix
#' @param phylo whether to use the given tree to construct the similarity matrix K
#' @param est_ssq estimate prior effect size variances s^2 using MLE
#' @param ssq length-L initialization s^2 for each effect. Default: NULL -> 0.2 * var(y) for every effect
#' @param ssq_range lower and upper search bounds for each s^2, if estimated. Default: NULL -> c(0, 1)
#' @param pi0 length-p vector of prior causal probability for each SNP; must sum to 1 Default: 1/p for every SNP
#' @param est_sigmasq estimate variance sigma^2
#' @param est_tausq estimate both variances sigma^2 and tau^2
#' @param sigmasq initial value for sigma^2. Default: NULL -> var(y)
#' @param tausq initial value for tau^2
#' @param method either `"moments"` (method of moments) or `"MLE"` (maximum likelihood)
#' @param sigmasq_range lower and upper bounds for sigma^2, if estimated using MLE
#' @param tausq_range lower and upper bounds for tau^2
#' @param prior_tol threshold below which an estimated s^2 is floored to exactly zero
#' @param PIP p x L initializations of PIPs. Default: 1/#SNPs for each SNP and effect
#' @param mu p x L initializations of mu. Default: 0 for each SNP and effect
#' @param maxiter maximum number of SuSiE iterations
#' @param PIP_tol convergence threshold for PIP difference between iterations
#' @param LD whether to return the LD matrix
#' @param verbose whether to print updates
#'
#' @returns A list including the following elements:
#'
#' \item{PIP}{A p by L matrix of posterior inclusion probabilities.}
#'
#' \item{marginalPIP}{A length p vector of marginalized PIPs.}
#'
#' \item{mu}{A p by L matrix of posterior means, conditional on inclusion.}
#'
#' \item{lbf}{Log Bayes factor for each single effect.}
#'
#' \item{lbf_variable}{Log Bayes factor for each variable within each single
#'   effect.}
#'
#' \item{ssq}{A length L vector of prior variances of effect sizes (fixed
#'  or estimated).}
#'
#' \item{sigmasq}{Residual variance (fixed or estimated).}
#'
#' \item{tausq}{Variance contribution from K (fixed or estimated).}
#'
#' \item{converged}{\code{TRUE} if IBSS converged within the tolerance,
#'   otherwise \code{FALSE}.}
#'
#' \item{n_iterations}{Number of IBSS iterations run.}
#'
#' \item{PIP_prev}{A p by L matrix of posterior inclusion probabilities at the
#'  previous iteration.}
#'
#' \item{final_pip_diff}{Largest absolute entry difference between previous and
#' current PIP matrix.}
#'
#' \item{variants}{Vector of variant names, if it exists.}
#'
#' \item{determinant_MOM}{Determinant of the matrix inversion to perform
#' method-of-moments.}
#'
#' \item{LD}{If requested, the LD matrix.}
#'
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
#' y <- 0.8 * rowSums(X[, 1:8]) + drop(crossprod(chol(0.3 * K + diag(500)), rnorm(500)))
#' fit <- susieK(data = list(X = X, y = y, tree = tree), L = 10, phylo = TRUE)
susieK <- function(data, L, K = NULL, phylo = TRUE,
                   est_ssq = TRUE, ssq = NULL, ssq_range = NULL, pi0 = NULL,
                   est_sigmasq = TRUE, est_tausq = TRUE,
                   sigmasq = NULL, tausq = 0,
                   method = "moments",
                   sigmasq_range = NULL, tausq_range = NULL,
                   prior_tol = 1e-9,
                   PIP = NULL, mu = NULL,
                   maxiter = 100, PIP_tol = 1e-4, LD = FALSE, verbose = FALSE) {
  y <- data$y
  X <- data$X
  tree <- data$tree
  n <- nrow(X); p <- ncol(X)

  # check tree
  if (phylo && is.null(K)) {
    if (is.null(tree)) {
      stop("`data$tree` must be supplied when `phylo = TRUE`.")
    }
    if (!inherits(tree, "phylo")) {
      stop("`data$tree` must be a `phylo` object (e.g. from ape::read.tree()).")
    }
    if (is.null(rownames(X))) {
      stop("`data$X` must have rownames matching the tree's tip labels ",
           "when `phylo = TRUE`.")
    }
    missing_tips <- setdiff(rownames(X), tree$tip.label)
    if (length(missing_tips) > 0) {
      stop(length(missing_tips), " sample(s) in rownames(X) are not tips in the tree: ",
           paste(head(missing_tips, 5), collapse = ", "),
           if (length(missing_tips) > 5) ", ...")
    }
  }

  # pre-processing
  y <- as.vector(y) - mean(y)
  var_y <- var(y)

  X <- sweep(X, 2, colMeans(X), FUN = "-")
  col_sd <- apply(X, 2, function(x) sd(x))
  col_sd[col_sd < .Machine$double.eps] <- 1
  X <- sweep(X, 2, col_sd, FUN = "/")

  if (LD) {
    ld <- t(X) %*% X / n
  } else {
    ld = NULL
  }

  if (is.null(rownames(X))) rownames(X) <- paste0("sample_", seq(1:n))
  if (is.null(names(y))) names(y) <- rownames(X)

  samples  <- names(y)
  variants <- colnames(X)

  if (phylo) {
    if (!is.null(K)) warning("`K` is ignored when `phylo = TRUE`; using the tree.")
    K <- ape::vcv.phylo(tree)[samples, samples]
  } else if (is.null(K)) {
    K <- tcrossprod(X)
    message("K required if not using tree; using XX^T")
  }

  if (is.null(ssq))       ssq       <- rep(0.2 * var_y, L)
  if (is.null(sigmasq))   sigmasq   <- var_y
  if (is.null(ssq_range)) ssq_range <- c(0, 1)
  if (is.null(PIP)) PIP <- matrix(1/p, p, L)
  if (is.null(mu))  mu  <- matrix(0,   p, L)

  lbf_variable <- matrix(0, p, L)
  lbf <- numeric(L)

  logpi0 <- if (is.null(pi0)) rep(log(1/p), p) else {
    out <- rep(-Inf, p)
    out[pi0 > 0] <- log(pi0[pi0 > 0])
    out
  }

  # --- eigendecomposition of K (n x n) for the GLS weights ---
  eig     <- eigen(K, symmetric = TRUE)
  eigvals <- rev(eig$values)
  if (any(eigvals < -1e-8)) {
    warning("K is not positive semi-definite; setting negative eigenvalues to 0.")
  }
  eigvals[eigvals < 0] <- 0
  Q       <- eig$vectors[, rev(seq_len(ncol(eig$vectors)))]

  Z       <- crossprod(Q, X)     # Q'X  (n x p)
  y_tilde <- crossprod(Q, y)     # Q'y  (n-vector)

  w <- 1 / (tausq * eigvals + sigmasq)

  diagXtOmegaX <- colSums(Z^2 * w)
  XtOmegay     <- crossprod(Z, w * y_tilde)

  # --- eigendecomposition of XX' (n x n) for fast MoMK ---
  eig_XX    <- eigen(tcrossprod(X), symmetric = TRUE)   # one-time O(n^3)
  D_Z       <- rev(eig_XX$values)
  U         <- eig_XX$vectors[, rev(seq_len(n))]
  Z_new     <- crossprod(U, X)                           # U'X  (n x p)
  y_new     <- as.numeric(crossprod(U, y))               # U'y  (n-vector)

  diagXtX   <- colSums(Z_new^2)                          # diag(X'X),   O(np)
  diagXtXsq <- as.numeric(crossprod(Z_new^2, D_Z))       # diag((X'X)^2), O(np)
  trXtX     <- sum(D_Z)                                  # tr(X'X) = sum of eigenvalues of XX'

  # --- other MoMK invariants ---
  yty  <- as.numeric(crossprod(y))
  Xty  <- crossprod(X, y)    # p-vector

  trK <- sum(eigvals)
  trXtKX <- sum(rowSums(Z^2) * eigvals)
  determinant_MoM <- det(matrix(c(n, trK, trXtX, trXtKX), 2, 2, byrow = TRUE))

  omega <- diagXtOmegaX + matrix(1 / ssq, nrow = p, ncol = L, byrow = TRUE)

  converged <- FALSE

  for (it in seq_len(maxiter)) {
    if (verbose) cat("Iteration", it, "\n")
    PIP_prev <- PIP

    for (l in seq_len(L)) {
      b <- rowSums(mu * PIP) - mu[,l] * PIP[,l]

      XtOmegaXb <- crossprod(Z, w * (Z %*% b))
      XtOmegar  <- XtOmegay - XtOmegaXb

      if (est_ssq) {
        f <- function(x) {
          val <- -0.5 * log(1 + x * diagXtOmegaX) +
            x * XtOmegar^2 / (2 * (1 + x * diagXtOmegaX)) + logpi0
          -logsumexp(val)
        }
        opt    <- optimize(f, ssq_range, tol = sqrt(.Machine$double.eps))
        ssq_candidate <- opt$minimum
        if (f(ssq_candidate) <= f(ssq[l])) {
          ssq[l] <- ssq_candidate
        }
        if (ssq[l] < prior_tol) ssq[l] <- 0
        if (verbose) cat(sprintf("Update s^2 for effect %d to %f\n", l, ssq[l]))
      }

      omega[,l]        <- diagXtOmegaX + 1 / ssq[l]
      mu[,l]           <- XtOmegar / omega[,l]
      lbf_variable[,l] <- XtOmegar^2 / (2 * omega[,l]) - 0.5 * log(omega[,l] * ssq[l])

      logPIP  <- lbf_variable[,l] + logpi0
      lbf[l]  <- logsumexp(logPIP)
      PIP[,l] <- exp(logPIP - lbf[l])
    }

    PIP_diff <- max(abs(PIP_prev - PIP))
    if (verbose) cat("Max PIP diff:", PIP_diff, "\n")
    if (PIP_diff < PIP_tol) { converged <- TRUE; break }

    if (est_sigmasq || est_tausq) {
      if (method == "moments") {
        res <- MoMK(PIP, mu, omega, sigmasq, tausq, n,
                    Z_new, D_Z, y_new,
                    Xty, yty,
                    diagXtX, diagXtXsq,
                    trK = trK, trXtX, trXtKX,
                    est_sigmasq, est_tausq, verbose)
        sigmasq <- max(res$sigmasq, var_y / 10000)
        tausq   <- res$tausq
      } else {
        stop("MLE not yet implemented")
      }

      w            <- 1 / (tausq * eigvals + sigmasq)
      diagXtOmegaX <- colSums(Z^2 * w)
      XtOmegay     <- crossprod(Z, w * y_tilde)
    }

  }

  n_iterations <- if (exists("it")) it else 0
  marginalPIP <- 1 - apply(1 - PIP, 1, prod)

  list(PIP = PIP, marginalPIP = marginalPIP, mu = mu, omega = omega,
       lbf = lbf, lbf_variable = lbf_variable,
       ssq = ssq, sigmasq = sigmasq,
       tausq = tausq, converged = converged,
       n_iterations = n_iterations, PIP_prev = PIP_prev, final_pip_diff = PIP_diff,
       variants = variants,
       determinant_MoM = determinant_MoM, LD = ld)
}

# ──────────────────────────────────────────────────────────────────────────────
# susieKv2
#
# SuSiE with an arbitrary similarity matrix K for the residual covariance.
# Model:  Y = X beta + epsilon,   epsilon ~ N(0, tau^2 K + sigma^2 I)
#
# Identical to susieK except the MoM step differs.
# ──────────────────────────────────────────────────────────────────────────────
#' Title
#' @param data a list containing a vector of outcomes y, data matrix X, and optionally a tree
#' @param L number of modeled causal effects
#' @param K a similarity matrix
#' @param phylo whether to use the given tree to construct the similarity matrix K
#' @param est_ssq estimate prior effect size variances s^2 using MLE
#' @param ssq length-L initialization s^2 for each effect. Default: NULL -> 0.2 * var(y) for every effect
#' @param ssq_range lower and upper search bounds for each s^2, if estimated. Default: NULL -> c(0, 1)
#' @param pi0 length-p vector of prior causal probability for each SNP; must sum to 1 Default: 1/p for every SNP
#' @param est_sigmasq estimate variance sigma^2
#' @param est_tausq estimate both variances sigma^2 and tau^2
#' @param sigmasq initial value for sigma^2. Default: NULL -> var(y)
#' @param tausq initial value for tau^2
#' @param sigmasq_range lower and upper bounds for sigma^2, if estimated using MLE
#' @param tausq_range lower and upper bounds for tau^2
#' @param prior_tol threshold below which an estimated s^2 is floored to exactly zero
#' @param PIP p x L initializations of PIPs. Default: 1/#SNPs for each SNP and effect
#' @param mu p x L initializations of mu. Default: 0 for each SNP and effect
#' @param maxiter maximum number of SuSiE iterations
#' @param PIP_tol convergence threshold for PIP difference between iterations
#' @param LD whether to return the LD matrix
#' @param verbose whether to print updates
#'
#' @returns A list including the following elements:
#'
#' \item{PIP}{A p by L matrix of posterior inclusion probabilities.}
#'
#' \item{marginalPIP}{A length p vector of marginalized PIPs.}
#'
#' \item{mu}{A p by L matrix of posterior means, conditional on inclusion.}
#'
#' \item{lbf}{Log Bayes factor for each single effect.}
#'
#' \item{lbf_variable}{Log Bayes factor for each variable within each single
#'   effect.}
#'
#' \item{ssq}{A length L vector of prior variances of effect sizes (fixed
#'  or estimated).}
#'
#' \item{sigmasq}{Residual variance (fixed or estimated).}
#'
#' \item{tausq}{Variance contribution from K (fixed or estimated).}
#'
#' \item{converged}{\code{TRUE} if IBSS converged within the tolerance,
#'   otherwise \code{FALSE}.}
#'
#' \item{n_iterations}{Number of IBSS iterations run.}
#'
#' \item{PIP_prev}{A p by L matrix of posterior inclusion probabilities at the
#'  previous iteration.}
#'
#' \item{final_pip_diff}{Largest absolute entry difference between previous and
#' current PIP matrix.}
#'
#' \item{variants}{Vector of variant names, if it exists.}
#'
#' \item{determinant_MOM}{Determinant of the matrix inversion to perform
#' method-of-moments.}
#'
#' \item{LD}{If requested, the LD matrix.}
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
#' y <- 0.8 * rowSums(X[, 1:8]) + drop(crossprod(chol(0.3 * K + diag(500)), rnorm(500)))
#' fit <- susieKv2(data = list(X = X, y = y, tree = tree), L = 10, phylo = TRUE)
susieKv2 <- function(data, L, K = NULL, phylo = TRUE,
                     est_ssq     = TRUE,  ssq = NULL, ssq_range = NULL, pi0 = NULL,
                     est_sigmasq = TRUE,  est_tausq = TRUE,
                     sigmasq = NULL, tausq = 0,
                     sigmasq_range = NULL, tausq_range = NULL,
                     prior_tol = 1e-9,
                     PIP = NULL, mu = NULL,
                     maxiter = 100, PIP_tol = 1e-4, LD = FALSE, verbose = FALSE) {

  y <- data$y
  X <- data$X
  tree <- data$tree
  n <- nrow(X); p <- ncol(X)

  # check tree
  if (phylo && is.null(K)) {
    if (is.null(tree)) {
      stop("`data$tree` must be supplied when `phylo = TRUE`.")
    }
    if (!inherits(tree, "phylo")) {
      stop("`data$tree` must be a `phylo` object (e.g. from ape::read.tree()).")
    }
    if (is.null(rownames(X))) {
      stop("`data$X` must have rownames matching the tree's tip labels ",
           "when `phylo = TRUE`.")
    }
    missing_tips <- setdiff(rownames(X), tree$tip.label)
    if (length(missing_tips) > 0) {
      stop(length(missing_tips), " sample(s) in rownames(X) are not tips in the tree: ",
           paste(head(missing_tips, 5), collapse = ", "),
           if (length(missing_tips) > 5) ", ...")
    }
  }

  # pre-processing
  y <- as.vector(y) - mean(y)
  var_y <- var(y)

  X <- sweep(X, 2, colMeans(X), FUN = "-")
  col_sd <- apply(X, 2, function(x) sd(x))
  col_sd[col_sd < .Machine$double.eps] <- 1
  X <- sweep(X, 2, col_sd, FUN = "/")

  if (LD) {
    ld <- t(X) %*% X / n
  } else {
    ld = NULL
  }

  if (is.null(rownames(X))) rownames(X) <- paste0("sample_", seq(1:n))
  if (is.null(names(y))) names(y) <- rownames(X)

  samples  <- names(y)
  variants <- colnames(X)

  if (phylo) {
    if (!is.null(K)) warning("`K` is ignored when `phylo = TRUE`; using the tree.")
    K <- ape::vcv.phylo(tree)[samples, samples]
  } else if (is.null(K)) {
    K <- tcrossprod(X)
    message("K required if not using tree; using XX^T")
  }

  # ── initializations ──────────────────────────────────────────────────────────
  if (is.null(ssq))       ssq       <- rep(0.2 * var_y, L)
  if (is.null(sigmasq))   sigmasq   <- var_y
  if (is.null(ssq_range)) ssq_range <- c(0, 1)
  if (is.null(PIP)) PIP <- matrix(1 / p, p, L)
  if (is.null(mu))  mu  <- matrix(0,     p, L)

  lbf_variable <- matrix(0, p, L)
  lbf          <- numeric(L)

  logpi0 <- if (is.null(pi0)) {
    rep(log(1 / p), p)
  } else {
    out <- rep(-Inf, p)
    out[pi0 > 0] <- log(pi0[pi0 > 0])
    out
  }

  # ── eigen decomposition of K ─────────────────────────────────────────────────
  eig     <- eigen(K, symmetric = TRUE)
  eigvals <- rev(eig$values)
  if (any(eigvals < -1e-8)) {
    warning("K is not positive semi-definite; setting negative eigenvalues to 0.")
  }
  eigvals[eigvals < 0] <- 0
  Q       <- eig$vectors[, rev(seq_len(ncol(eig$vectors)))]

  Z       <- crossprod(Q, X)   # Q'X,  n x p
  y_tilde <- crossprod(Q, y)   # Q'y,  length-n

  # ── precompute invariants ─────────────────────────────────────────────────────
  trK  <- sum(eigvals)
  trK2 <- sum(eigvals^2)

  yty  <- as.numeric(crossprod(y_tilde))           # y'y = ||y_tilde||^2
  ytKy <- sum(eigvals * y_tilde^2)                 # y'Ky

  Xty   <- as.numeric(crossprod(Z, y_tilde))       # X'y  = Z'y_tilde
  XtKy  <- as.numeric(crossprod(Z, eigvals * y_tilde))  # X'Ky = Z'(Lambda y_tilde)

  diagXtX  <- colSums(Z^2)                         # diag(X'X),  length-p
  diagXtKX <- as.numeric(crossprod(Z^2, eigvals))  # diag(X'KX), length-p

  # ── GLS weights and sufficient stats ─────────────────────────────────────────
  w            <- 1 / (tausq * eigvals + sigmasq)  # Omega^{-1} diagonal in eigenbasis
  diagXtOmegaX <- as.numeric(crossprod(Z^2, w))    # diag(X' Omega^{-1} X)
  XtOmegay     <- as.numeric(crossprod(Z, w * y_tilde))

  determinant_MoM <- det(matrix(c(n, trK, trK, trK2), 2, 2, byrow = TRUE))

  omega <- diagXtOmegaX + matrix(1 / ssq, nrow = p, ncol = L, byrow = TRUE)

  # ── main loop ─────────────────────────────────────────────────────────────────
  converged <- FALSE

  for (it in seq_len(maxiter)) {
    if (verbose) cat("Iteration", it, "\n")
    PIP_prev <- PIP

    # -- single-effect updates --
    for (l in seq_len(L)) {
      b_minus_l     <- rowSums(mu * PIP) - mu[, l] * PIP[, l]
      XtOmegaXb     <- as.numeric(crossprod(Z, w * as.numeric(Z %*% b_minus_l)))
      XtOmegar      <- XtOmegay - XtOmegaXb

      if (est_ssq) {
        f <- function(x) {
          val <- -0.5 * log(1 + x * diagXtOmegaX) +
            x * XtOmegar^2 / (2 * (1 + x * diagXtOmegaX)) + logpi0
          -logsumexp(val)
        }
        opt <- optimize(f, ssq_range, tol = sqrt(.Machine$double.eps))
        ssq_candidate <- opt$minimum
        if (f(ssq_candidate) <= f(ssq[l])) {
          ssq[l] <- ssq_candidate
        }
        if (ssq[l] < prior_tol) ssq[l] <- 0
        if (verbose) cat(sprintf("  s^2[%d] -> %f\n", l, ssq[l]))
      }

      omega[, l]        <- diagXtOmegaX + 1 / ssq[l]
      mu[, l]           <- XtOmegar / omega[, l]
      lbf_variable[, l] <- XtOmegar^2 / (2 * omega[, l]) - 0.5 * log(omega[, l] * ssq[l])

      logPIP  <- lbf_variable[, l] + logpi0
      lbf[l]  <- logsumexp(logPIP)
      PIP[, l] <- exp(logPIP - lbf[l])
    }

    # -- convergence check --
    PIP_diff <- max(abs(PIP_prev - PIP))
    if (verbose) cat("  Max PIP diff:", PIP_diff, "\n")
    if (PIP_diff < PIP_tol) { converged <- TRUE; break }

    # -- variance component update (MoMKv2) --
    if (est_sigmasq || est_tausq) {
      res <- MoMKv2(
        PIP = PIP, mu = mu, omega = omega,
        sigmasq = sigmasq, tausq = tausq, n = n,
        Z = Z, eigvals = eigvals, y_tilde = y_tilde,
        Xty = Xty, XtKy = XtKy,
        yty = yty, ytKy = ytKy,
        diagXtX = diagXtX, diagXtKX = diagXtKX,
        trK = trK, trK2 = trK2,
        est_sigmasq = est_sigmasq, est_tausq = est_tausq,
        verbose = verbose
      )
      sigmasq <- max(res$sigmasq, var_y / 10000)
      tausq   <- res$tausq

      w            <- 1 / (tausq * eigvals + sigmasq)
      diagXtOmegaX <- as.numeric(crossprod(Z^2, w))
      XtOmegay     <- as.numeric(crossprod(Z, w * y_tilde))
    }

  }
  n_iterations <- if (exists("it")) it else 0
  marginalPIP <- 1 - apply(1 - PIP, 1, prod)

  list(
    PIP         = PIP,
    marginalPIP = marginalPIP,
    mu          = mu,
    omega       = omega,
    lbf         = lbf,
    lbf_variable = lbf_variable,
    ssq         = ssq,
    sigmasq     = sigmasq,
    tausq       = tausq,
    converged   = converged,
    n_iterations = n_iterations,
    PIP_prev = PIP_prev,
    final_pip_diff = PIP_diff,
    variants    = variants,
    determinant_MoM = determinant_MoM,
    LD = ld
  )
}

# ──────────────────────────────────────────────────────────────────────────────
# susieKv3
#
# SuSiE with an arbitrary similarity matrix K.
# Model:  Y = X beta + epsilon,   epsilon ~ N(0, tau^2 K + sigma^2 I)
#
# Uses VCupdateK (ELBO-based IRLS) instead of MoM for (sigma^2, tau^2).
# ──────────────────────────────────────────────────────────────────────────────
susieKv3 <- function(data, L, K = NULL, phylo = TRUE,
                     est_ssq = TRUE, ssq = NULL, ssq_range = NULL, pi0 = NULL,
                     est_sigmasq = TRUE, est_tausq = TRUE,
                     sigmasq = NULL, tausq = 0,
                     sigmasq_range = NULL, tausq_range = NULL,
                     prior_tol = 1e-9,
                     PIP = NULL, mu = NULL,
                     maxiter = 100, PIP_tol = 1e-4,
                     maxiter_vc = 20, tol_vc = 1e-8,
                     LD = FALSE,
                     verbose = FALSE) {

  y <- data$y
  X <- data$X
  tree <- data$tree
  n <- nrow(X); p <- ncol(X)

  # check tree
  if (phylo && is.null(K)) {
    if (is.null(tree)) {
      stop("`data$tree` must be supplied when `phylo = TRUE`.")
    }
    if (!inherits(tree, "phylo")) {
      stop("`data$tree` must be a `phylo` object (e.g. from ape::read.tree()).")
    }
    if (is.null(rownames(X))) {
      stop("`data$X` must have rownames matching the tree's tip labels ",
           "when `phylo = TRUE`.")
    }
    missing_tips <- setdiff(rownames(X), tree$tip.label)
    if (length(missing_tips) > 0) {
      stop(length(missing_tips), " sample(s) in rownames(X) are not tips in the tree: ",
           paste(head(missing_tips, 5), collapse = ", "),
           if (length(missing_tips) > 5) ", ...")
    }
  }

  # pre-processing
  y <- as.vector(y) - mean(y)
  var_y <- var(y)

  X <- sweep(X, 2, colMeans(X), FUN = "-")
  col_sd <- apply(X, 2, function(x) sd(x))
  col_sd[col_sd < .Machine$double.eps] <- 1
  X <- sweep(X, 2, col_sd, FUN = "/")

  if (LD) {
    ld <- t(X) %*% X / n
  } else {
    ld = NULL
  }

  if (is.null(rownames(X))) rownames(X) <- paste0("sample_", seq(1:n))
  if (is.null(names(y))) names(y) <- rownames(X)

  samples  <- names(y)
  variants <- colnames(X)

  if (phylo) {
    if (!is.null(K)) warning("`K` is ignored when `phylo = TRUE`; using the tree.")
    K <- ape::vcv.phylo(tree)[samples, samples]
  } else if (is.null(K)) {
    K <- tcrossprod(X)
    message("K required if not using tree; using XX^T")
  }

  # ── initializations ───────────────────────────────────────────────────────────
  if (is.null(ssq))       ssq       <- rep(0.2 * var_y, L)
  if (is.null(sigmasq))   sigmasq   <- var_y
  if (is.null(ssq_range)) ssq_range <- c(0, 1)
  if (is.null(PIP)) PIP <- matrix(1 / p, p, L)
  if (is.null(mu))  mu  <- matrix(0,     p, L)

  lbf_variable <- matrix(0, p, L)
  lbf          <- numeric(L)

  logpi0 <- if (is.null(pi0)) rep(log(1 / p), p) else {
    out <- rep(-Inf, p); out[pi0 > 0] <- log(pi0[pi0 > 0]); out
  }

  # ── eigendecomposition of K ───────────────────────────────────────────────────
  eig     <- eigen(K, symmetric = TRUE)
  eigvals <- rev(eig$values)
  if (any(eigvals < -1e-8)) {
    warning("K is not positive semi-definite; setting negative eigenvalues to 0.")
  }
  eigvals[eigvals < 0] <- 0
  Q       <- eig$vectors[, rev(seq_len(ncol(eig$vectors)))]

  Z       <- crossprod(Q, X)            # Q'X,  n x p
  y_tilde <- as.numeric(crossprod(Q, y)) # Q'y, length-n

  # ── GLS weights and sufficient statistics ────────────────────────────────────
  w            <- 1 / (tausq * eigvals + sigmasq)
  diagXtOmegaX <- as.numeric(crossprod(Z^2, w))
  XtOmegay     <- as.numeric(crossprod(Z, w * y_tilde))

  omega <- diagXtOmegaX + matrix(1 / ssq, nrow = p, ncol = L, byrow = TRUE)

  # ── main loop ─────────────────────────────────────────────────────────────────
  converged <- FALSE

  for (it in seq_len(maxiter)) {
    if (verbose) cat("Iteration", it, "\n")
    PIP_prev <- PIP

    # -- single-effect updates --
    for (l in seq_len(L)) {
      b_minus_l <- rowSums(mu * PIP) - mu[, l] * PIP[, l]
      XtOmegaXb <- as.numeric(crossprod(Z, w * as.numeric(Z %*% b_minus_l)))
      XtOmegar  <- XtOmegay - XtOmegaXb

      if (est_ssq) {
        f <- function(x) {
          val <- -0.5 * log(1 + x * diagXtOmegaX) +
            x * XtOmegar^2 / (2 * (1 + x * diagXtOmegaX)) + logpi0
          -logsumexp(val)
        }
        opt <- optimize(f, ssq_range, tol = sqrt(.Machine$double.eps))
        ssq_candidate <- opt$minimum
        if (f(ssq_candidate) <= f(ssq[l])) {
          ssq[l] <- ssq_candidate
        }
        if (ssq[l] < prior_tol) ssq[l] <- 0
        if (verbose) cat(sprintf("  s^2[%d] -> %f\n", l, ssq[l]))
      }

      omega[, l]        <- diagXtOmegaX + 1 / ssq[l]
      mu[, l]           <- XtOmegar / omega[, l]
      lbf_variable[, l] <- XtOmegar^2 / (2 * omega[, l]) - 0.5 * log(omega[, l] * ssq[l])

      logPIP   <- lbf_variable[, l] + logpi0
      lbf[l]   <- logsumexp(logPIP)
      PIP[, l] <- exp(logPIP - lbf[l])
    }

    # -- convergence check --
    PIP_diff <- max(abs(PIP_prev - PIP))
    if (verbose) cat("  Max PIP diff:", PIP_diff, "\n")
    if (PIP_diff < PIP_tol) { converged <- TRUE; break }

    # -- variance component update (ELBO-based IRLS) --
    if (est_sigmasq || est_tausq) {
      res <- VCupdateK(PIP, mu, omega, sigmasq, tausq,
                       Z, eigvals, y_tilde,
                       est_sigmasq, est_tausq,
                       maxiter_vc, tol_vc, verbose)
      sigmasq <- max(res$sigmasq, var_y / 10000)
      tausq   <- res$tausq

      w            <- 1 / (tausq * eigvals + sigmasq)
      diagXtOmegaX <- as.numeric(crossprod(Z^2, w))
      XtOmegay     <- as.numeric(crossprod(Z, w * y_tilde))
    }

  }
  n_iterations <- if (exists("it")) it else 0
  marginalPIP <- 1 - apply(1 - PIP, 1, prod)

  list(
    PIP          = PIP,
    marginalPIP  = marginalPIP,
    mu           = mu,
    omega        = omega,
    lbf          = lbf,
    lbf_variable = lbf_variable,
    ssq          = ssq,
    sigmasq      = sigmasq,
    tausq        = tausq,
    converged    = converged,
    n_iterations = n_iterations,
    PIP_prev     = PIP_prev,
    final_pip_diff = PIP_diff,
    variants     = variants,
    LD = ld
  )
}

#' Extract credible sets from a susieK output.
#'
#' @param PIP p x L PIP matrix output by susieK
#' @param coverage desired coverage level for each credible set
#' @param purity sets with minimum absolute correlation < purity are removed
#' @param LD LD matrix (equal to X'X/n)
#' @param V precomputed p x p matrix of eigenvectors of X'X
#' @param Dsq precomputed length-p vector of eigenvalues of X'X
#' @param n sample size
#' @param dedup remove duplicate CS's
#'
#' @returns A list of credible sets.
#' @export
#'
#' @examples
#' #' set.seed(123)
#' tree <- ape::rcoal(500)
#' e <- tree$edge
#' S <- matrix(FALSE, max(e), 100)
#' for (i in seq_len(nrow(e)))
#'   S[e[i, 2], ] <- xor(S[e[i, 1], ], runif(100) < (1 - exp(-tree$edge.length[i])) / 2)
#' X <- S[1:500, ] * 1
#' rownames(X) <- tree$tip.label
#' X <- X[, apply(X, 2, var) > 0]
#' K <- ape::vcv.phylo(tree)
#' y <- 0.8 * rowSums(X[, 1:8]) + drop(crossprod(chol(0.3 * K + diag(500)), rnorm(500)))
#' fit <- susieK(data = list(X = X, y = y, tree = tree), L = 10, LD = TRUE, phylo = TRUE)
#' CS <- cred(fit$PIP, LD = fit$LD)
cred <- function(PIP, coverage = 0.9, purity = 0.5,
                 LD = NULL, V = NULL, Dsq = NULL, n = NULL,
                 dedup = TRUE) {

  if ((is.null(V) || is.null(Dsq) || is.null(n)) && is.null(LD)) {
    stop("Missing inputs for purity filtering: provide either LD or all of V, Dsq, and n")
  }

  L <- ncol(PIP)
  cs_list <- list()

  for (l in seq_len(L)) {
    pip_l <- PIP[, l]
    sortinds <- order(pip_l, decreasing = TRUE)
    ind <- which(cumsum(pip_l[sortinds]) >= coverage)[1]
    credset <- sortinds[seq_len(ind)]

    # Single-variable CS always passes purity
    if (length(credset) == 1) {
      cs_list <- c(cs_list, list(credset))
      next
    }

    rows <- credset

    # Compute local LD block
    if (!is.null(LD)) {
      LDloc <- LD[rows, rows]
    } else {
      LDloc <- (V[rows, ] * Dsq) %*% t(V[rows, ]) / n
    }

    if (min(abs(LDloc)) > purity) {
      cs_list <- c(cs_list, list(sort(credset)))
    }
  }

  if (dedup && length(cs_list) > 1) {
    cs_list <- unique(cs_list)
  }

  return(cs_list)
}
