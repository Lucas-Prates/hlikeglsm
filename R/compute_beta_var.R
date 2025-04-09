compute_beta_var = function(
  x,
  z,
  beta,
  gamma,
  eta,
  predictions,
  z_distribution,
  link,
  similarity,
  var_type,
  variance_c = function(n){return(n * log(log(n)))}
) {
  dim_beta = length(beta)
  n_samples = nrow(z)
  beta_var = matrix(NA, nrow = dim_beta + 1, ncol = dim_beta + 1)
  i_bb = compute_fisher_beta_beta(
    x,
    beta,
    gamma,
    eta,
    predictions,
    link
  )
  if (var_type == "optimistic") {
    tryCatch(
      expr = {
        beta_var = solve(i_bb)
      },
      error = function(e) {
        return()
      }
    )
    beta_var = variance_c(n_samples) * beta_var
    return(beta_var)
  }
  if (var_type == "asymp_exact") {
    stop("need to implement this correcty!")
    i_beta_z_dependence_term = compute_dependence_term(
      x,
      z,
      beta,
      gamma,
      eta,
      predictions,
      z_distribution,
      link,
      similarity
    )
    tryCatch(
      expr = {
        beta_var = solve(i_bb - i_beta_z_dependence_term)
      },
      error = function(e) {
        return()
      }
    )
    return(beta_var)
  }
}

compute_fisher_beta_beta = function(
  x,
  beta,
  gamma,
  eta,
  predictions,
  link
) {
  dim_beta = length(beta)
  # position 1 is for the intercept
  i_bb = matrix(0, nrow = dim_beta + 1, ncol = dim_beta + 1)
  if (link == "logit") {
    w = predictions * (1 - predictions)
  }
  for (k in 1:(dim_beta + 1)) {
    if (k == 1) {
      x_k = 1
    } else {
      # offset because of the intercept
      x_k = x[, , k - 1]
    }
    for (r in 1:(dim_beta + 1)) {
      if (r == 1) {
        x_r = 1
      } else {
        # offset because of the intercept
        x_r = x[, , r - 1]
      }
      if (r < k) {
        i_bb[k, r] = i_bb[r, k]
      } else {
        if (link == "logit") {
          i_bb[k, r] = sum(x_k * w * x_r) / 2
        }
      }
    }
  }

  return(i_bb)
}


compute_dependence_term = function(
  x,
  z,
  beta,
  gamma,
  eta,
  predictions,
  z_distribution,
  link,
  similarity
) {
  dim_beta = length(beta)
  n_samples = nrow(z)
  dim_latent = ncol(z)
  term = matrix(0, nrow = dim_beta + 1, ncol = dim_beta + 1)
  if (link == "logit") {
    w = predictions * (1 - predictions)
  }
  if (similarity == "inner_product") {
    alpha_diff = function(z_i, z_j) {return(z_j)}
  }
  if (similarity == "euclidian_norm") {
    alpha_diff = function(z_i, z_j) {return((-2) * (z_i - z_j))}
  }
  if (z_distribution$name == "spherical_normal") {
    i_zz_z_distribution_term = diag(1 / (gamma$sd ^ 2), nrow = dim_latent)
  }
  if (z_distribution$name == "gmm") {
    i_zz_z_distribution_term = diag(0, nrow = dim_latent)
  }
  for (i in 1:n_samples) {
    ### Compute the i_bz fisher information term
    i_bz = matrix(0, nrow = dim_beta + 1, ncol = dim_latent)
    for (r in 1:(dim_beta + 1)) {
      if (r == 1) {
        x_r = 1
      } else {
        # offset because of the intercept
        x_r = x[j, i, r - 1]
      }
      for (j in 1:n_samples) {
        if (i != j) {
          term_z_j = w[j, i] * x_r * alpha_diff(z[i, ], z[j, ])
          i_bz[r, ] = i_bz[r, ] + term_z_j
        }
      }
    }
    ###

    ### Compute the i_zz fisher information term
    i_zz = matrix(0, nrow = dim_latent, ncol = dim_latent)
    i_zz = i_zz + i_zz_z_distribution_term
    for (j in 1:n_samples) {
      if (i != j) {
        alpha_mat = alpha_diff(z[i, ], z[j, ]) %*% t(alpha_diff(z[i, ], z[j, ]))
        i_zz = i_zz + (w[j, i] * alpha_mat)
      }
    }
    ###
    term = term + (i_bz %*% solve(i_zz) %*% t(i_bz))
  }

  return(term)
}
