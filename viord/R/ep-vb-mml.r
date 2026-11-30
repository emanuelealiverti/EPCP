# Routines for maximum aproximate marginal likelihood
# 1] alternating optimisation

#' @noRd
check_spd_matrix = function(x, name, p){
	if(!is.matrix(x) || !is.numeric(x) || any(dim(x) != c(p, p))){
		stop(sprintf("%s must be a numeric %d x %d matrix.", name, p, p))
	}
	if(any(!is.finite(x))){
		stop(sprintf("%s must contain only finite values.", name))
	}
	if(!isSymmetric(x, tol = sqrt(.Machine$double.eps))){
		stop(sprintf("%s must be symmetric.", name))
	}
	is_spd = tryCatch({
		chol(x)
		TRUE
	}, error = function(e) FALSE)
	if(!is_spd){
		stop(sprintf("%s must be positive definite.", name))
	}
	invisible(TRUE)
}

# One threshold update. Both methods maximise the same objective,
#   sum_i log[ Phi((alpha_{y_i} - loc_i)/scale_i) - Phi((alpha_{y_i-1} - loc_i)/scale_i) ],
# "newton" through the dedicated Newton-Raphson step (tridiagonal Hessian, warm
# started at the current thresholds), "clm" through ordinal::clm.fit, which
# takes the scale as an offset on the log scale.
#' @noRd
# With fix_first = TRUE the first threshold is held at 0 (fix_alpha1), and the
# location is left to the intercept in X.
update_alpha = function(y, loc, scale = NULL, start = NULL, method = "newton",
			fix_first = FALSE){
	if(is.null(scale)) scale = rep(1, length(loc))
	if(fix_first && method != "newton")
		stop("fix_alpha1 = TRUE requires alpha_method = \"newton\".")
	if(method == "clm"){
		if(!requireNamespace("ordinal", quietly = TRUE))
			stop("alpha_method = \"clm\" requires the ordinal package.")
		if(all(scale == 1)){
			suppressWarnings(ordinal::clm.fit(y = y, offset = loc,
							  link = 'probit')$alpha)
		} else {
			suppressWarnings(ordinal::clm.fit(y = y, offset = loc,
							  S.offset = log(scale),
							  link = 'probit')$alpha)
		}
	} else {
		if(is.null(start)) {
			start = init_alpha(y, loc, scale)
			if(fix_first) start = start - start[1]
		}
		drop(newton_thresholds(as.integer(y), loc, scale, start,
				       fix_first = fix_first)$alpha)
	}
}

# Starting thresholds: quantiles of the implied marginal distribution of z,
# used only when no previous thresholds are available.
#' @noRd
init_alpha = function(y, loc, scale){
	prop = cumsum(table(y)) / length(y)
	prop = prop[-length(prop)]
	prop = pmin(pmax(prop, 1e-6), 1 - 1e-6)
	sd_z = sqrt(stats::var(loc) + mean(scale^2))
	as.numeric(mean(loc) + sd_z * stats::qnorm(prop))
}

# Is the location of the latent scale shared between the thresholds and the
# coefficients? Returns "intercept" if X has a constant column, "span" if a
# combination of the columns of X and Z reproduces the constant vector (e.g. a
# full set of dummies), and NA otherwise. The span test is a least-squares fit
# of the constant on (X, Z), skipped for very wide designs.
#' @noRd
location_confounding = function(X, Z = NULL, max_cols = 2000){
	const = apply(X, 2, function(v) all(v == v[1]) && v[1] != 0)
	if(any(const)) return("intercept")
	W = if(!is.null(Z) && NCOL(Z) > 1) cbind(X, Z) else X
	if(NCOL(W) > max_cols) return(NA_character_)
	one = rep(1, NROW(W))
	r = qr.resid(qr(W), one)
	if(sqrt(mean(r^2)) < 1e-6) "span" else NA_character_
}

#' @noRd
check_random_effects = function(Z = NULL, Z_group = NULL, n){
	if(is.null(Z)){
		if(!is.null(Z_group)){
			stop("Z_group was provided, but Z is NULL.")
		}
		return(list(Z = matrix(0, n, 1), Z_group = 0L,
			    has_random = FALSE, labels = NULL))
	}

	if(!is.matrix(Z) || !is.numeric(Z)){
		stop("Z must be a numeric matrix.")
	}
	if(NROW(Z) != n){
		stop("Z must have the same number of rows as X.")
	}

	q = NCOL(Z)
	if(q <= 1){
		return(list(Z = matrix(0, n, 1), Z_group = 0L,
			    has_random = FALSE, labels = NULL))
	}

	if(is.null(Z_group)){
		stop("Z_group must be provided when Z has columns.")
	}
	if(length(Z_group) != q){
		stop("Z_group must have length equal to ncol(Z).")
	}
	if(any(is.na(Z_group))){
		stop("Z_group cannot contain NA values.")
	}

	labels = unique(as.character(Z_group))
	Z_group = as.integer(match(as.character(Z_group), labels) - 1L)
	list(Z = Z, Z_group = Z_group, has_random = TRUE, labels = labels)
}

#' @noRd
check_prior = function(prior, p, algorithm, has_random = FALSE){
	if(!is.list(prior)){
		stop("prior must be a list.")
	}

	check_mu0 = function(){
		if(is.null(prior$mu0)){
			stop(sprintf("For %s, prior must contain mu0.", algorithm))
		}
		if(!is.numeric(prior$mu0) || length(prior$mu0) != p){
			stop(sprintf("For %s, prior$mu0 must be a numeric vector of length %d.", algorithm, p))
		}
		if(any(!is.finite(prior$mu0))){
			stop(sprintf("For %s, prior$mu0 must contain only finite values.", algorithm))
		}
	}

	check_mu0()

	if(algorithm == "VB_prior"){
		if(is.null(prior$a0) || is.null(prior$b0)){
			stop(sprintf("For %s, prior must contain mu0, a0, and b0.", algorithm))
		}
		if(!is.numeric(prior$a0) || length(prior$a0) != 1 || !is.finite(prior$a0) || prior$a0 <= 0){
			stop(sprintf("For %s, prior$a0 must be a strictly positive finite number.", algorithm))
		}
		if(!is.numeric(prior$b0) || length(prior$b0) != 1 || !is.finite(prior$b0) || prior$b0 <= 0){
			stop(sprintf("For %s, prior$b0 must be a strictly positive finite number.", algorithm))
		}
		if(algorithm == "VB_prior" && has_random){
			if(is.null(prior$au0) || is.null(prior$bu0)){
				stop("For VB_prior with random effects, prior must contain au0 and bu0.")
			}
			if(!is.numeric(prior$au0) || length(prior$au0) != 1 || !is.finite(prior$au0) || prior$au0 <= 0){
				stop("For VB_prior, prior$au0 must be a strictly positive finite number.")
			}
			if(!is.numeric(prior$bu0) || length(prior$bu0) != 1 || !is.finite(prior$bu0) || prior$bu0 <= 0){
				stop("For VB_prior, prior$bu0 must be a strictly positive finite number.")
			}
		}
	} else if(algorithm == "PMF_mixed"){
		if(!has_random){
			stop("PMF_mixed requires a random-effects design Z (with at least two columns) and Z_group.")
		}
		if(is.null(prior$Q0)){
			stop("For PMF_mixed, prior must contain mu0, Q0, and s_sigma.")
		}
		check_spd_matrix(prior$Q0, "prior$Q0 for PMF_mixed", p)
		if(!is.numeric(prior$s_sigma) || length(prior$s_sigma) != 1 || !is.finite(prior$s_sigma) || prior$s_sigma <= 0){
			stop("For PMF_mixed, prior$s_sigma must be a strictly positive finite number.")
		}
	} else {
		if(is.null(prior$S0) || is.null(prior$Q0)){
			stop(sprintf("For %s, prior must contain mu0, S0, and Q0.", algorithm))
		}
		check_spd_matrix(prior$S0, sprintf("prior$S0 for %s", algorithm), p)
		check_spd_matrix(prior$Q0, sprintf("prior$Q0 for %s", algorithm), p)
	}

	invisible(TRUE)
}

#' @noRd
optim_ep_ml = function(Y, X, prior, control = viord.control()){

	check_prior(prior, NCOL(X), "EP")

	# Under EP the term depending on the thresholds is sum_i log Z_i, where Z_i is
	# a normal probability with the CAVITY moments of z_i, not the posterior ones:
	# location xi' Sigma_{-i} r_{-i} and scale sqrt(1 + xi' Sigma_{-i} xi) > 1.
	# Before the first fit no cavity is available and the posterior linear
	# predictor with unit scale is used instead.
	optim_alpha = function(response, loc, scale, start) {
		update_alpha(response, loc, scale, start, control$alpha_method,
			     fix_first = control$fix_alpha1)
	}

	run_ep = function(alpha) {
		ep_ordinal(Y = as.numeric(Y),
			   X = X,
			   alpha = c(-Inf, alpha, Inf),
			   mu0 = prior$mu0,
			   S0 = prior$S0,
			   Q0 = prior$Q0,
			   maxit = control$maxit_inner,
			   tresh = control$tol_inner,
			   min_iter = control$min_iter,
			   verbose = control$verbose >= 2,
			   full_out = control$full_out)
	}

	if(control$fix_alpha){
		alpha = control$alpha_init
		tmp = run_ep(alpha)
		return(list('est' = tmp, 'alpha' = c(-Inf, alpha, Inf), 'it_outer' = 1L,
			    'conv_outer' = TRUE))
	}

	conv = FALSE
	ll_old = Inf
	it = 0
	alpha = control$alpha_init
	target = list(loc = numeric(NROW(X)), scale = NULL)

	while(!conv & it < control$maxit_outer) {
		if(is.null(alpha) || it > 0)
			alpha = optim_alpha(Y, target$loc, target$scale, alpha)
		tmp = run_ep(alpha)
		ll = tmp$logZ
		target = if(is.null(tmp$cavity_mean))
				list(loc = drop(X %*% tmp$m), scale = NULL)
			else list(loc = tmp$cavity_mean, scale = tmp$cavity_sd)
		# relative tolerance: the log marginal likelihood scales with n
		conv = (it + 1 >= control$min_iter) &&
			abs(ll - ll_old) < control$tol_outer * (1 + abs(ll))
		ll_old = ll
		it = it + 1
		if(control$verbose >= 1)
			cat(sprintf("outer %3d | logZ %.6g%s\n", it, ll,
				    if(conv) " | converged" else ""))
	}
	if(!conv && control$verbose >= 1)
		cat("outer loop reached maxit_outer without converging\n")

	out = list('est' = tmp, 'alpha' = c(-Inf, alpha, Inf), 'it_outer' = it,
		   'conv_outer' = conv)
	return(out)
}



#' @noRd
optim_vb_ml = function(Y, X, prior, vb_factor = "MF",
		       Z = NULL, Z_group = NULL, control = viord.control()){

	vb_factor = match.arg(vb_factor, c("MF", "PMF", "VB_prior", "PMF_mixed"))
	random = check_random_effects(Z = Z, Z_group = Z_group, n = NROW(X))
	if(random$has_random && !(vb_factor %in% c("VB_prior", "PMF_mixed"))){
		stop("Z and Z_group are currently supported only with algorithm = 'VB_prior' or 'PMF_mixed'.")
	}
	check_prior(prior, NCOL(X), vb_factor, has_random = random$has_random)

	# Optimizer for alpha. The only ELBO term depending on alpha is
	#   sum_i log[ Phi((alpha_{y_i} - xi_i)/sigma_i) - Phi((alpha_{y_i-1} - xi_i)/sigma_i) ],
	# where (xi_i, sigma_i) are the location and scale of q(z_i). Under MF the
	# scale is 1 and xi_i is the linear predictor, but under PMF q(z_i) has its
	# own location xiZ and scale sigmaZ > 1. Ignoring the scale shrinks the
	# thresholds towards zero.
	optim_alpha = function(response, lin_pred, scale = NULL, start = NULL) {
		update_alpha(response, lin_pred, scale, start, control$alpha_method,
			     fix_first = control$fix_alpha1)
	}

	# location and scale of q(z) that define the threshold step
	alpha_target = function(tmp, lp) {
		if(vb_factor %in% c("PMF", "PMF_mixed") && !is.null(tmp$xiZ)){
			list(loc = tmp$xiZ, scale = tmp$sigmaZ)
		} else {
			list(loc = lp, scale = NULL)
		}
	}

	# state carried from one threshold iteration to the next
	warm_state = function(tmp) {
		switch(vb_factor,
		       MF        = tmp["m"],
		       PMF       = tmp["meanZ"],
		       VB_prior  = tmp[c("m_joint", "sigma_b2_b", "sigma_u2_b")],
		       PMF_mixed = tmp[c("meanZ", "sigma_u2_b", "a_u_b")])
	}

	run_inner = function(alpha, init) {
		common = list(Y = as.numeric(Y),
			      X = X,
			      alpha = c(-Inf, alpha, Inf),
			      mu0 = prior$mu0,
			      maxit = control$maxit_inner,
			      tresh = control$tol_inner,
			      min_iter = control$min_iter,
			      conv_crit = control$conv_crit,
			      verbose = control$verbose >= 2,
			      full_out = control$full_out,
			      init = init)
		args = switch(vb_factor,
			MF        = c(common, list(S0 = prior$S0, Q0 = prior$Q0)),
			PMF       = c(common, list(S0 = prior$S0, Q0 = prior$Q0)),
			VB_prior  = c(common, list(a0 = prior$a0, b0 = prior$b0,
						   Z = random$Z, Z_group = random$Z_group,
						   au0 = if(random$has_random) prior$au0 else NA_real_,
						   bu0 = if(random$has_random) prior$bu0 else NA_real_)),
			PMF_mixed = c(common, list(Q0 = prior$Q0,
						   Z = random$Z, Z_group = random$Z_group,
						   s_sigma = prior$s_sigma)))
		fun = switch(vb_factor,
			     MF        = vb_ordinal,
			     PMF       = pmf_ordinal,
			     VB_prior  = vb_ordinal_prior,
			     PMF_mixed = pmf_ordinal_mixed)
		do.call(fun, args)
	}

	if(control$fix_alpha){
		alpha = control$alpha_init
		tmp = run_inner(alpha, NULL)
		return(list('est' = tmp, 'alpha' = c(-Inf, alpha, Inf), 'it_outer' = 1L,
			    'conv_outer' = TRUE))
	}

	conv   = FALSE
	ll_old = Inf
	it     = 0
	alpha  = control$alpha_init
	init   = NULL
	target = list(loc = rep(0, NROW(X)), scale = NULL)
	state_old = NULL # used by the "coef" convergence criterion

	while(!conv & it < control$maxit_outer) {
		if(is.null(alpha) || it > 0)
			alpha = optim_alpha(Y, target$loc, target$scale, alpha)
		tmp = run_inner(alpha, init)
		ll = tmp$elbo
		lp = drop(X %*% tmp$m)
		if(vb_factor %in% c("VB_prior", "PMF_mixed") && random$has_random){
			lp = lp + drop(random$Z %*% tmp$m_u)
		}
		target = alpha_target(tmp, lp)
		if(control$warm_start) init = warm_state(tmp)

		if(control$conv_crit == "coef"){
			# monitor thresholds and coefficients rather than the ELBO
			state = c(alpha, tmp$m, if(is.null(tmp$m_u)) NULL else tmp$m_u)
			conv = !is.null(state_old) &&
				max(abs(state - state_old) / (1 + abs(state))) < control$tol_outer
			state_old = state
		} else {
			# relative tolerance: the ELBO scales with n
			conv = abs(ll - ll_old) < control$tol_outer * (1 + abs(ll))
		}
		conv = conv && (it + 1 >= control$min_iter)
		ll_old = ll
		it = it + 1
		if(control$verbose >= 1)
			cat(sprintf("outer %3d | elbo %.6g | inner it %d%s\n", it, ll,
				    tmp$it, if(conv) " | converged" else ""))
	}
	if(!conv && control$verbose >= 1)
		cat("outer loop reached maxit_outer without converging\n")

	out = list('est' = tmp, 'alpha' = c(-Inf, alpha, Inf), 'it_outer' = it,
		   'conv_outer' = conv)
	return(out)
}



# Crude optimization with optim (unefficient)

#' @noRd
optim_vb_brute = function(Y,X,prior){

	K = length(levels(Y))
	# optimize via optim creating a dedicated function
	fn = function(pars) {
		aa = t2a(pars)
		tmp = vb_ordinal(Y = as.numeric(Y), 
				 X = X, 
				 alpha = aa, 
				 mu0 = prior$mu0,
				 S0 = prior$S0,
				 Q0 = prior$Q0,
				 maxit = 100, 
				 full_out = F)
		-tmp$elbo
	}
	margL = try(optim(rep(0,K-2), fn))
	aa = t2a(margL$par)
	tmp = vb_ordinal(Y = as.numeric(Y), 
			 X = X, 
			 alpha = aa, 
			 mu0 = prior$mu0,
			 S0 = prior$S0,
			 Q0 = prior$Q0,
			 maxit = 500, 
			 full_out = F)
	return(list('est' = tmp, 'alpha' = aa))
}



#' @noRd
optim_ep_brute = function(Y,X,prior){

	K = length(levels(Y))
	# optimize via optim creating a dedicated function
	fn = function(pars) {
		aa = t2a(pars)
		tmp = ep_ordinal(Y = as.numeric(Y), 
				 X = X, 
				 alpha = aa, 
				 mu0 = prior$mu0,
				 S0 = prior$S0,
				 Q0 = prior$Q0,
				 maxit = 100, 
				 full_out = F)
		-tmp$logZ
	}
	margL = try(optim(rep(0,K-2), fn))
	aa = t2a(margL$par)
	tmp = ep_ordinal(Y = as.numeric(Y), 
			 X = X, 
			 alpha = aa, 
			 mu0 = prior$mu0,
			 S0 = prior$S0,
			 Q0 = prior$Q0,
			 maxit = 500, 
			 full_out = F)
	return(list('est' = tmp, 'alpha' = aa))
}
