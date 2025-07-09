# TODO: implement all these computations in c++
compute_hinfo_beta_beta = function(
  x,
  beta,
  gamma,
  eta,
  probabilities,
  link
) {
  dim_beta = length(beta)
  # position 1 is for the intercept
  i_bb = matrix(0, nrow = dim_beta + 1, ncol = dim_beta + 1)
  if (link == "logit") {
    w = probabilities * (1 - probabilities)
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

compute_hinfo_beta_z = function(
  x,
  z,
  beta,
  gamma,
  eta,
  probabilities,
  link,
  similarity
) {
  dim_latent = ncol(z)
  n_samples = nrow(z)
  dim_beta = length(beta)
  i_bz = matrix(0, nrow = dim_beta + 1, ncol = n_samples * dim_latent)
  if (link == "logit") {
    w = probabilities * (1 - probabilities)
  }

  for (r in 1:(dim_beta + 1)) {

    for (k in 1:n_samples) {
      index_start = (dim_latent * (k - 1)) + 1
      index_end = dim_latent * k
      terms_sum = rep(0, dim_latent)
      for (i in 1:n_samples){
        if (r == 1) {
          x_ikr = 1
        } else {
          # offset because of the intercept
          x_ikr = x[i, k, r - 1]
        }
        if (similarity == "inner_product") {
          term = w[i, k] * x_ikr * z[i, ]
        }
        if (similarity == "euclidean_norm") {
          term = 2 * w[i, k] * x_ikr * (z[k, ] - z[i, ])
        }
        terms_sum = terms_sum + term
      }
      i_bz[r, index_start:index_end] = terms_sum
    }
  }

  return(i_bz)
}

compute_hinfo_z_z = function(
  x,
  z,
  beta,
  gamma,
  eta,
  probabilities,
  link,
  similarity,
  z_distribution
) {
  dim_latent = ncol(z)
  n_samples = nrow(z)
  dim_beta = length(beta)
  nd = n_samples * dim_latent
  i_zz = matrix(0, nrow = nd, ncol = nd)
  if (link == "logit") {
    w = probabilities * (1 - probabilities)
  }

  ### compute off-diagonal terms
  for (r in 1:n_samples) {
    index_start_r = (dim_latent * (r - 1)) + 1
    index_end_r = dim_latent * r
    for (k in min((r + 1), n_samples - 1):n_samples) {
      index_start_k = (dim_latent * (k - 1)) + 1
      index_end_k = dim_latent * k
      if (similarity == "inner_product") {
        term = w[r, k] * (z[k, ] %*% t(z[r, ]))
      }
      if (similarity == "euclidean_norm") {
        term = 4 * w[r, k] * ((z[k, ] - z[r, ]) %*% t(z[r, ] - z[k, ]))
      }
      i_zz[index_start_r:index_end_r, index_start_k:index_end_k] = term
      i_zz[index_start_k:index_end_k, index_start_r:index_end_r] = t(term)
    }
  }
  ###

  ### compute diagonal terms
  for (k in 1:n_samples) {
    index_start = (dim_latent * (k - 1)) + 1
    index_end = dim_latent * k
    terms_sum = matrix(0, dim_latent, dim_latent)
    for (i in 1:n_samples) {
      if (similarity == "inner_product") {
        term = w[i, k] * (z[i, ] %*% t(z[i, ]))
      }
      if (similarity == "euclidean_norm") {
        term = 4 * w[i, k] * ((z[k, ] - z[i, ]) %*% t(z[k, ] - z[i, ]))
      }
      terms_sum = terms_sum + term
    }
    if (z_distribution$name == "spherical_normal") {
      z_dist_var = diag(1 / gamma$sd ^ 2, dim_latent)
    }
    if (z_distribution$name == "gmm") {
      # TODO: the variance is incorrect for the GMM! Change it!
      z_dist_var = diag(1, dim_latent)
    }
    terms_sum = terms_sum + z_dist_var
    i_zz[index_start:index_end, index_start:index_end] = terms_sum
  }
  ###

  return(i_zz)
}
