compute_coefficients_vcov = function(
  X,
  z,
  coefficients,
  gamma,
  y_distribution,
  interaction,
  y_sd = NULL
) {
  dim_coefficients = length(coefficients)
  n_nodes = nrow(z)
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
    n_nodes,
    X,
    z,
    coefficients,
    interaction,
    y_distribution,
    y_sd
  )
  i_bb = compute_ibb(
    n_nodes,
    X,
    weights
  )

  ### if the euclidean interaction is used, the beta-beta component of the
  ### inverse of the h-information the inverse of the beta-beta
  ### of the h-information
  if (interaction == "euclidean") {
    tryCatch(
      expr = {
        beta_var = matrix(NA, nrow = dim_coefficients, ncol = dim_coefficients)
        beta_var = solve(i_bb)
      },
      error = function(e) {
        return()
      }
    )
    return(beta_var)
  }
  ###

  i_bz = compute_ibz(
    n_nodes,
    X,
    z,
    weights,
    interaction
  )
  i_zz = compute_izz(
    n_nodes,
    z,
    weights,
    interaction,
    z_sd,
    nre_sd
  )

  tryCatch(
    expr = {
      beta_var = matrix(NA, nrow = dim_coefficients, ncol = dim_coefficients)
      inv_i_zz = solve(i_zz)
      beta_var = solve(i_bb - i_bz %*% inv_i_zz %*% t(i_bz))
    },
    error = function(e) {
      return()
    }
  )
  return(beta_var)
}
