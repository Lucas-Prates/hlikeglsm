#' Initialize glsm parameters
#'
#' @param z_initialization An n x d matrix containing initial values of the latent
#' variable z. The default is NULL, which then uses random initialization
#' for the models
#' @param y Adjacency matrix
#' @param regression_data List containing the x and y regression matrix/vector
#' @param n_samples Number of nodes
#' @param dim_latent Dimension of the latent space
#' @param y_distribution String containing the name of the distribution of y
#' @param link Link function
#' @param interaction String containing the name of the interaction function
#'
#' @return Returns a list with initialized values of z, gamma, beta and the
#' intercept
initialize_glsm = function(
  z_initialization,
  y,
  regression_data,
  n_samples,
  dim_latent,
  y_distribution,
  link,
  interaction,
  z_norm_threshold
) {
  if (is.character(z_initialization)) {
    if (z_initialization == "random") {
      gamma = list()
      if ((interaction == "nre_euclidean") || (interaction == "nre_inner_product")) {
        gamma$sd = runif(1, 0.25, 0.5)
        gamma$nre_sd = runif(1, 0.25, 0.5)
      } else if (interaction == "nre") {
        gamma$nre_sd = runif(1, 0.25, 0.5)
      } else {
        gamma$sd = rgamma(1, 0.25, 0.5)
      }
      z = sample_from_z(
        n_samples,
        dim_latent,
        interaction,
        gamma$sd,
        gamma$nre_sd
      )
      } else {
      stop("The argument z must be initialized as 'random' or as a matrix")
    }
  } else {
      z = z_initialization
      gamma = list()
      if ((interaction == "nre_euclidean") || (interaction == "nre_inner_product")) {
        gamma$sd = sd(z[, 2:dim_latent])
        gamma$nre_sd = sd(z[, 1])
      } else if (interaction == "nre") {
        gamma$nre_sd = sd(z)
      } else {
        gamma$sd = sd(z)
      }
  }
  for(i in 1:n_samples) {
    if (dim_latent > 1) {
      if (norm(z[i, ], "2") > z_norm_threshold) {
        z[i, ] = 0.99 * z_norm_threshold * z[i, ] / norm(z[i, ], "2")
      }
    }
    if (dim_latent == 1) {
      if (norm(z[i ], "2") > z_norm_threshold) {
        z[i] = 0.99 * z_norm_threshold * z[i] / norm(z[i], "2")
      }

    }
  }

  z_regression_vector = vectorize_z(
    n_samples,
    interaction,
    z
  )
  update_beta_info = update_beta_glsm(
    x = regression_data$vectorized_x,
    y = regression_data$vectorized_y,
    y_distribution = y_distribution,
    z_regression_vector = z_regression_vector,
    initial_beta = NULL,
    initial_intercept = NULL,
    link = link
  )
  intercept = update_beta_info$intercept
  beta = update_beta_info$beta

  # intercept / z mean correction
  dim_latent = ncol(z)
  if ((interaction == "nre_inner_product") || (interaction == "nre_euclidean")) {
    mean_nre = mean(z[, 1])
    mean_z = apply(z[, 2:dim_latent], 2, mean)
    z[, 1] = z[, 1] - mean_nre
    z[, 2:dim_latent] = z[, 2:dim_latent] - rep(mean_z, each = n_samples)
    if (interaction == "nre_inner_product") {
      intercept = intercept + (2 * mean_nre) + (mean_z %*% mean_z)
    }
    if (interaction == "nre_euclidean") {
      intercept = intercept + (2 * mean_nre)
    }
  } else if (interaction == "nre") {
    mean_nre = mean(z)
    z = z - mean_nre
    intercept = intercept + (2 * mean_nre)
  } else {
    mean_z = apply(z, 2, mean)
    z = z - rep(mean_z, n_samples)
    if (interaction == "inner_product") {
      intercept = intercept + (mean_z %*% mean_z)
    }
  }

  logdensity_z = compute_logdensity_z(
    interaction,
    z,
    gamma
  )
  loglike = update_beta_info$loglike
  hlikelihood = loglike + logdensity_z
  y_sd = update_beta_info$y_sd
  initialization_data = list(
    z = z,
    gamma = gamma,
    intercept = intercept,
    beta = beta,
    hlikelihood = hlikelihood,
    y_sd = y_sd
  )

  return(initialization_data)
}
