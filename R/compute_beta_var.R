
compute_beta_var = function(
  x,
  z,
  intercept,
  beta,
  gamma,
  y_distribution,
  interaction,
  y_sd = NULL
) {
  dim_beta = length(beta)
  n_samples = nrow(z)
  beta_var = NULL

  # if a sd is NULL, we replace by a decoy numeric value for c++ compatibility
  z_sd = gamma$sd
  nre_sd = gamma$nre_sd
  if(is.null(z_sd)) {
    z_sd = 1
  }

  if(is.null(nre_sd)) {
    nre_sd = 1
  }

  if (is.null(y_sd)) {y_sd = 1;}
  weights = compute_weights (
    n_samples,
    x,
    z,
    intercept,
    beta,
    interaction,
    y_distribution,
    y_sd
  )
  i_bb = compute_ibb(
    n_samples,
    x,
    weights
  )
  i_bz = compute_ibz(
    n_samples,
    x,
    z,
    weights,
    interaction
  )
  i_zz = compute_izz(
    n_samples,
    z,
    weights,
    interaction,
    z_sd,
    nre_sd
  )

  tryCatch(
    expr = {
      beta_var = matrix(NA, nrow = dim_beta + 1, ncol = dim_beta + 1)
      inv_i_zz = solve(i_zz)
      beta_var = solve(i_bb - i_bz %*% inv_i_zz %*% t(i_bz))
    },
    error = function(e) {
      return()
    }
  )
  return(beta_var)
}

#' Computes the variance for the beta parameters in the Latent
#' Space Model
#'
#' @param glsm_obj Computes the edges probabilities from a fitted LSM
#' @param x The covariate array matrix used to fit the model
#'
#' @return A p x p variance-covariance matrix of the estimator for beta
#'
#' @export
get_glsm_variance = function(
  glsm_obj,
  x = NULL
) {
  if (!is(glsm_obj, "lsm")) {
    stop("Object must be a member of the 'lsm' class!")
  }
  # if (!is.null(glsm_obj$beta_var)) {
  #   beta_var = glsm_obj$beta_var
  # }
  else {
    if (is.null(x)) {
      stop("Covariates array 'x' cannot be NULL when the glsm variance is null!")
    }
    metadata = glsm_obj$metadata
    beta_var = compute_beta_var(
      x,
      glsm_obj$z,
      glsm_obj$intercept,
      glsm_obj$beta,
      glsm_obj$gamma,
      metadata$y_distribution,
      metadata$interaction,
      glsm_obj$y_sd
    )
  }
  return(beta_var)
}
