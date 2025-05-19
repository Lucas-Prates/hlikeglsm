
compute_beta_var = function(
  x,
  z,
  beta,
  gamma,
  z_distribution,
  link,
  similarity,
  var_type
) {
  dim_beta = length(beta)
  n_samples = nrow(z)
  similarity_function = create_similarity_function(similarity)
  link_function = create_link_function(link)

  eta_probabilities_info = compute_eta_probabilities(
    n_samples,
    x,
    z,
    beta,
    link_function,
    similarity_function
  )
  eta = eta_probabilities_info$eta
  probabilities = eta_probabilities_info$probabilities
  beta_var = NULL
  i_bb = compute_hinfo_beta_beta(
    x,
    beta,
    gamma,
    eta,
    probabilities,
    link
  )
  i_bz = compute_hinfo_beta_z(
    x,
    z,
    beta,
    gamma,
    eta,
    probabilities,
    link,
    similarity
  )
  i_zz = compute_hinfo_z_z(
    x,
    z,
    beta,
    gamma,
    eta,
    probabilities,
    link,
    similarity,
    z_distribution
  )
  if (var_type == "asymp_exact") {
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
  }
  return(beta_var)
}

#' Computes the variance for the beta parameters in the Latent
#' Space Model
#'
#' @param lsm_obj Computes the edges probabilities from a fitted LSM
#' @param x The covariate array matrix used to fit the model
#'
#' @return A p x p variance-covariance matrix of the estimator for beta
#'
#' @export
get_lsm_variance = function(
  lsm_obj,
  x = NULL
) {
  if (!is(lsm_obj, "lsm")) {
    stop("Object must be a member of the 'lsm' class!")
  }
  if (!is.null(lsm_obj$beta_var)) {
    beta_var = lsm_obj$beta_var
  }
  else {
    if (is.null(x)) {
      stop("Covariates array 'x' cannot be NULL when the LSM variance is null!")
    }
    metadata = lsm_obj$metadata
    beta_var = compute_beta_var(
      x,
      lsm_obj$z,
      lsm_obj$beta,
      lsm_obj$gamma,
      metadata$z_distribution,
      metadata$link,
      metadata$similarity,
      metadata$var_type
    )
  }
  return(beta_var)
}
