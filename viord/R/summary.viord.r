#' Summary method for viord objects
#'
#' Summarizes the fitted variational ordinal model, showing posterior estimates,
#' uncertainty, and approximate log marginal likelihood.
#'
#' @param object An object of class \code{"viord"}.
#' @param ci Logical. If \code{TRUE}, include credible intervals in the
#'   coefficient table.
#' @param level Confidence level for credible intervals (default 0.95).
#' @param ... Additional arguments (ignored).
#'
#' @return An object of class \code{"summary.viord"}.
#' @export
summary.viord <- function(object, ci = FALSE, level = 0.95, ...) {
  if (!inherits(object, "viord"))
    stop("object must be of class 'viord'")

  est <- object$est
  m <- est$m
  S <- est$S

  se <- sqrt(diag(S))
  z <- qnorm(1 - (1 - level) / 2)
  lower <- m - z * se
  upper <- m + z * se

  coef_names <- object$coef.names
  if (is.null(coef_names))
    coef_names <- paste0("beta[", seq_along(m), "]")

  coef_table <- cbind(m, se, lower, upper)
  rownames(coef_table) <- coef_names
  colnames(coef_table) <- c("Estimate", "Std. Error", "Lower", "Upper")
  if(!ci) coef_table = coef_table[, 1:2, drop = FALSE] # drop intervals


  # Thresholds (cutpoints)
  alpha <- object$alpha
  thresholds <- NULL
  if (!is.null(alpha)) {
    alpha <- alpha[is.finite(alpha)]
    thresholds <- matrix(alpha, ncol = 1)
    rownames(thresholds) <- paste0("alpha[", seq_along(alpha), "]")
    # an asterisk marks the threshold held fixed at 0 by fix_alpha1
    if (isTRUE(object$control$fix_alpha1))
      rownames(thresholds)[1] <- "alpha[1]*"
    colnames(thresholds) <- "Estimate"
  }

  # Determine algorithm and log marginal likelihood
  if (!is.null(est$logZ)) {
    log_marginal_lik <- est$logZ
    algorithm <- "EP"
  } else if (!is.null(est$elbo)) {
    log_marginal_lik <- est$elbo
    if (!is.null(est$sigmaZ)) {
      algorithm <- "PMF"
    } else {
      algorithm <- "MF"
    }
  } else {
    log_marginal_lik <- NA_real_
    algorithm <- "Unknown"
  }
  if (!is.null(object$algorithm))
    algorithm <- object$algorithm

  sigma_b2 <- NULL
  if (!is.null(est$sigma_b2_a) && !is.null(est$sigma_b2_b)) {
    sigma_b2 <- matrix(c(est$sigma_b2_a,
                         est$sigma_b2_b,
                         est$sigma_b2_mean,
                         est$sigma_b2_inv_mean),
                       nrow = 1)
    colnames(sigma_b2) <- c("a", "b", "Mean", "E[1/sigma2]")
    rownames(sigma_b2) <- "sigma_b2"
  }

  sigma_u2 <- NULL
  if (!is.null(est$sigma_u2_a) && length(est$sigma_u2_a) > 0) {
    sigma_u2 <- cbind(est$sigma_u2_a,
                      est$sigma_u2_b,
                      est$sigma_u2_mean,
                      est$sigma_u2_inv_mean)
    colnames(sigma_u2) <- c("a", "b", "Mean", "E[1/sigma2]")
    u_group_labels <- est$u_group
    if (!is.null(object$Z_group)) {
      u_group_labels <- unique(as.character(object$Z_group))
    }
    rownames(sigma_u2) <- paste0("sigma_u2[", u_group_labels, "]")
  }

  out <- list(
    coefficients = coef_table,
    thresholds = thresholds,
    log_marginal_lik = log_marginal_lik,
    algorithm = algorithm,
    sigma_b2 = sigma_b2,
    sigma_u2 = sigma_u2,
    # convergence of the outer (threshold) loop and of its last inner loop
    it_outer   = object$it_outer,
    conv_outer = object$conv_outer,
    it_inner   = est$it,
    conv_inner = est$conv,
    fix_alpha  = isTRUE(object$control$fix_alpha),
    control    = object$control
  )
  class(out) <- "summary.viord"
  out
}
#' @export
print.summary.viord <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nSummary of VI Ordinal Model\n")
  cat("Inference algorithm:", x$algorithm, "\n\n")

  cat("Posterior estimates:\n")
  print(noquote(format(round(x$coefficients, digits = digits), nsmall = 3, justify = "right")))
  
  if (!is.null(x$thresholds)) {
    cat("\nThreshold parameters (cutpoints):\n")
    print(noquote(format(round(x$thresholds, digits = digits), nsmall = 3, justify = "right")))
  }

  if (!is.null(x$sigma_b2)) {
    cat("\nFixed-effect variance sigma_b2 posterior:\n")
    print(noquote(format(round(x$sigma_b2, digits = digits),
                         nsmall = 3, justify = "right")))
  }

  if (!is.null(x$sigma_u2)) {
    cat("\nRandom-effect variance posterior:\n")
    print(noquote(format(round(x$sigma_u2, digits = digits),
                         nsmall = 3, justify = "right")))
  }

  cat("\n", convergence_message(x), "\n", sep = "")
  cat("Approx. log marginal likelihood:",
      format(x$log_marginal_lik, digits = digits), "\n")
  invisible(x)
}

#' @export
coef.viord <- function(object, what = c("beta", "alpha"), ...) {
  if (!inherits(object, "viord"))
    stop("object must be of class 'viord'")
  
  what <- match.arg(what)
  
  if (what == "beta") {
    m <- object$est$m
    coef_names <- object$coef.names
    if (is.null(coef_names))
      coef_names <- paste0("beta[", seq_along(m), "]")
    names(m) <- coef_names
    return(m)
  }
  
  if (what == "alpha") {
    alpha <- object$alpha
    if (is.null(alpha))
      return(NULL)
    alpha <- alpha[is.finite(alpha)]
    names(alpha) <- paste0("alpha[", seq_along(alpha), "]")
    return(alpha)
  }
}
#' @export
vcov.viord <- function(object, what = c("beta", "alpha"), ...) {
  if (!inherits(object, "viord"))
    stop("object must be of class 'viord'")
  
  what <- match.arg(what)
  
  if (what == "beta") {
    S <- object$est$S
    coef_names <- object$coef.names
    if (is.null(coef_names))
      coef_names <- paste0("beta[", seq_len(nrow(S)), "]")
    dimnames(S) <- list(coef_names, coef_names)
    return(S)
  }
  
  if (what == "alpha") {
    stop("No covariance matrix stored for 'alpha' parameters.")
  }
}

# One line on the convergence of the outer loop over the thresholds (VEM, or
# its EP counterpart) and of the latest inner loop
#' @noRd
convergence_message <- function(x) {
  ctrl  <- x$control
  inner <- if (is.null(x$it_inner)) {
    NULL
  } else if (isFALSE(x$conv_inner)) {
    sprintf("did NOT converge: stopped at maxit_inner = %s",
            ctrl$maxit_inner)
  } else {
    sprintf("converged in %s iterations", x$it_inner)
  }

  if (x$fix_alpha)
    return(paste0("Thresholds fixed; inner loop ",
                  if (is.null(inner)) "run once" else inner, "."))

  outer_name <- if (identical(x$algorithm, "EP")) "EP-EM" else "VEM"
  outer <- if (is.null(x$it_outer)) {
    NULL
  } else if (isTRUE(x$conv_outer)) {
    sprintf("%s converged after %s iterations (tol_outer = %s)",
            outer_name, x$it_outer, format(ctrl$tol_outer))
  } else {
    sprintf("%s did NOT converge: stopped at maxit_outer = %s",
            outer_name, ctrl$maxit_outer)
  }
  msg <- c(outer, if (!is.null(inner)) paste("latest inner loop", inner))
  paste0(paste(msg, collapse = "; "), ".")
}
