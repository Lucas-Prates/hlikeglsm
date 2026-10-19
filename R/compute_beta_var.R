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
