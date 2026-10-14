#' Initialize glsm parameters
#'
#' @param vectorized_data List containing the x and y vectorized matrix/vector
#' @param n_samples Number of nodes
#' @param dim_latent Dimension of the latent space
#' @param y_distribution String containing the name of the distribution of y
#' @param link Link function
#' @param interaction String containing the name of the interaction function
#' @param control A glsm_control object that contains the optimization settings
#'
#' @return Returns a list with initialized values of z, gamma, beta and the
#' intercept
initialize_glsm = function(
  vectorized_data,
  n_samples,
  dim_latent,
  y_distribution,
  link,
  interaction,
  control
) {
  if (is.character(control$z_initialization)) {
    if (control$z_initialization == "random") {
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
      z = control$z_initialization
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
      if (norm(z[i, ], "2") > control$z_norm_threshold) {
        z[i, ] = 0.99 * control$z_norm_threshold * z[i, ] / norm(z[i, ], "2")
      }
    }
    if (dim_latent == 1) {
      if (norm(z[i], "2") > control$z_norm_threshold) {
        z[i] = 0.99 * control$z_norm_threshold * z[i] / norm(z[i], "2")
      }

    }
  }

  z_regression_vector = vectorize_z(
    n_samples,
    interaction,
    z
  )
  update_beta_info = update_beta_glsm(
    vectorized_data,
    y_distribution = y_distribution,
    z_regression_vector = z_regression_vector,
    initial_beta = NULL,
    initial_intercept = NULL,
    link = link
  )
  intercept = update_beta_info$intercept
  beta = update_beta_info$beta

  # intercept / z mean correction
  corrected_data = correct_intercept(z, intercept, interaction)
  z = corrected_data$z
  intercept = corrected_data$intercept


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
