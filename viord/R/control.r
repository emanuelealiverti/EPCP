#' Control parameters for \code{viord}
#'
#' Collects the options that govern the two nested loops of \code{\link{viord}}:
#' the inner loop of the variational (or EP) algorithm, run at fixed thresholds,
#' and the outer loop that re-estimates the thresholds.
#'
#' @param maxit_inner Integer. Maximum number of iterations of the inner
#'   algorithm, at fixed thresholds.
#' @param maxit_outer Integer. Maximum number of threshold updates. Ignored when
#'   \code{fix_alpha = TRUE}, in which case a single inner fit is performed.
#' @param tol_inner Numeric. Convergence tolerance of the inner algorithm.
#' @param tol_outer Numeric. Convergence tolerance of the threshold loop.
#'   Both tolerances are relative: convergence is declared when the change in
#'   the objective is smaller than \code{tol * (1 + abs(objective))}, so that
#'   the same value is meaningful at any sample size.
#' @param alpha_method Character. How the thresholds are estimated at each
#'   outer iteration. \code{"newton"} (the default) runs a Newton-Raphson step
#'   on the exact objective, taking the location and scale of \eqn{q(z)} into
#'   account, with a tridiagonal Hessian; it is typically several times faster.
#'   \code{"clm"} delegates to \code{ordinal::clm.fit}, which requires the
#'   \pkg{ordinal} package and reaches the scale through its \code{S.offset}
#'   argument. The two agree to numerical accuracy and the option is kept mainly
#'   for cross-checking.
#' @param min_iter Integer. Minimum number of iterations before convergence may
#'   be declared, in both loops. Useful when two consecutive iterations may
#'   happen to agree before the algorithm has really settled.
#' @param conv_crit Character. \code{"elbo"} monitors the objective (the ELBO,
#'   or the EP log marginal likelihood); \code{"coef"} monitors the variational
#'   parameters themselves — posterior means, thresholds and log variance
#'   components — through the largest relative change
#'   \eqn{\max_j |\Delta \theta_j| / (1 + |\theta_j|)}. The latter is useful
#'   when the objective is nearly flat along directions in which the variance
#'   components still move, which is common with large \eqn{n}. Not used by
#'   \code{algorithm = "EP"}, whose inner loop always monitors its own
#'   objective.
#' @param warm_start Logical. If \code{TRUE}, each threshold iteration starts
#'   the inner algorithm from the state reached by the previous one instead of
#'   restarting from scratch. The fixed point is unchanged, but far fewer inner
#'   iterations are needed. Not used by \code{algorithm = "EP"}.
#' @param alpha_init Numeric vector of \code{K - 1} starting thresholds, or
#'   \code{NULL} to obtain them from a covariate-free fit. Required when
#'   \code{fix_alpha = TRUE}.
#' @param fix_alpha Logical. If \code{TRUE}, the thresholds are held fixed at
#'   \code{alpha_init} and the outer loop is skipped entirely.
#' @param fix_alpha1 Logical. If \code{TRUE}, the first threshold is fixed at
#'   \eqn{\alpha_1 = 0} and only \eqn{\alpha_2, \dots, \alpha_{K-1}} are
#'   estimated; the location of the latent scale is then carried by an
#'   intercept, which \code{X} must contain as a column of ones (with its own
#'   entry in the prior). The model is unchanged: the thresholds of the
#'   parametrization without intercept are \eqn{\alpha_k - \beta_0}.
#'   Default \code{FALSE}.
#'
#'   \strong{When to use it.} The outer loop updates the thresholds with the
#'   coefficients held fixed, and vice versa. If a combination of the columns
#'   of \code{X} and \code{Z} reproduces the constant vector, as happens with a
#'   full set of dummies (for instance one random intercept per country, or a
#'   factor coded without a reference level), a common shift of all thresholds
#'   can be traded against the same shift of those coefficients, and only the
#'   prior tells them apart. Alternating between the two then moves along this
#'   direction by tiny steps: the outer loop takes hundreds or thousands of
#'   iterations, each changing the thresholds very little, and may stop far
#'   from the optimum. With \code{fix_alpha1 = TRUE} the location belongs to the
#'   intercept, which is updated jointly with the other coefficients, and the
#'   outer loop typically converges in a handful of iterations. It is advised
#'   whenever several dummies (or uncentred covariates) are present;
#'   \code{\link{viord}} prints a message when it detects such a design.
#'   Centring the covariates helps for the same reason, but does not remove
#'   the problem for a full set of dummies. Requires
#'   \code{alpha_method = "newton"}.
#' @param verbose Integer. \code{0} prints nothing, \code{1} reports the
#'   progress of the threshold loop, \code{2} also reports the inner iterations.
#' @param full_out Logical. If \code{TRUE}, the returned object also carries the
#'   quantities used for diagnostics and posterior sampling (\code{xiZ},
#'   \code{sigmaZ}, the ELBO sequence, the convergence flag).
#'
#' @return A list of validated control parameters, to be passed as the
#'   \code{control} argument of \code{\link{viord}}.
#'
#' @seealso \code{\link{viord}}
#'
#' @examples
#' \dontrun{
#' # looser threshold loop, chatty output
#' viord(Y, X, prior, algorithm = "PMF",
#'       control = viord.control(maxit_outer = 200, tol_outer = 1e-4, verbose = 1))
#'
#' # intercept in X and alpha_1 = 0: advised with a full set of dummies,
#' # e.g. country random intercepts
#' viord(Y, cbind(1, X), prior, Z = Z, Z_group = Z_group,
#'       algorithm = "PMF_mixed", control = viord.control(fix_alpha1 = TRUE))
#'
#' # thresholds held fixed at known values
#' viord(Y, X, prior, algorithm = "PMF",
#'       control = viord.control(alpha_init = c(-0.5, 0.5), fix_alpha = TRUE))
#' }
#' @export
viord.control <- function(maxit_inner = 100,
                          maxit_outer = 100,
                          tol_inner   = 1e-6,
                          tol_outer   = 1e-6,
                          alpha_method = c("newton", "clm"),
                          min_iter    = 1,
                          conv_crit   = c("elbo", "coef"),
                          warm_start  = TRUE,
                          alpha_init  = NULL,
                          fix_alpha   = FALSE,
                          fix_alpha1  = FALSE,
                          verbose     = 0,
                          full_out    = TRUE) {

  conv_crit    <- match.arg(conv_crit)
  alpha_method <- match.arg(alpha_method)
  if (alpha_method == "clm" && !requireNamespace("ordinal", quietly = TRUE))
    stop("alpha_method = \"clm\" requires the ordinal package.")

  check_count <- function(x, name, min = 1) {
    if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x < min || x != as.integer(x))
      stop(sprintf("%s must be a single integer >= %d.", name, min))
    as.integer(x)
  }
  check_tol <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x <= 0)
      stop(sprintf("%s must be a single strictly positive number.", name))
    as.numeric(x)
  }
  check_flag <- function(x, name) {
    if (!is.logical(x) || length(x) != 1 || is.na(x))
      stop(sprintf("%s must be TRUE or FALSE.", name))
    x
  }

  maxit_inner <- check_count(maxit_inner, "maxit_inner")
  maxit_outer <- check_count(maxit_outer, "maxit_outer")
  tol_inner   <- check_tol(tol_inner,   "tol_inner")
  tol_outer   <- check_tol(tol_outer,   "tol_outer")
  min_iter    <- check_count(min_iter,  "min_iter")
  warm_start  <- check_flag(warm_start, "warm_start")
  fix_alpha   <- check_flag(fix_alpha,  "fix_alpha")
  fix_alpha1  <- check_flag(fix_alpha1, "fix_alpha1")
  full_out    <- check_flag(full_out,   "full_out")

  verbose <- check_count(verbose, "verbose", min = 0)
  if (verbose > 2) stop("verbose must be 0, 1 or 2.")

  if (!is.null(alpha_init)) {
    if (!is.numeric(alpha_init) || any(!is.finite(alpha_init)))
      stop("alpha_init must be a numeric vector of finite values.")
    if (is.unsorted(alpha_init, strictly = TRUE))
      stop("alpha_init must be strictly increasing.")
  }
  if (fix_alpha && is.null(alpha_init))
    stop("fix_alpha = TRUE requires alpha_init.")
  if (fix_alpha1) {
    if (alpha_method != "newton")
      stop("fix_alpha1 = TRUE requires alpha_method = \"newton\".")
    if (!is.null(alpha_init) && alpha_init[1] != 0)
      stop("with fix_alpha1 = TRUE, alpha_init[1] must be 0.")
  }

  list(maxit_inner = maxit_inner,
       maxit_outer = maxit_outer,
       tol_inner   = tol_inner,
       tol_outer   = tol_outer,
       alpha_method = alpha_method,
       min_iter    = min_iter,
       conv_crit   = conv_crit,
       warm_start  = warm_start,
       alpha_init  = alpha_init,
       fix_alpha   = fix_alpha,
       fix_alpha1  = fix_alpha1,
       verbose     = verbose,
       full_out    = full_out)
}
