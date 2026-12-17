#' Initialize glsm parameters
#'
#' @param vectorized_data List containing the x and y vectorized matrix/vector
#' @param n_nodes Number of nodes
#' @param intercept A flag indicating if the intercept is present
#' @param dim_latent Dimension of the latent space
#' @param y_distribution String containing the name of the distribution of y
#' @param link Link function
#' @param interaction String containing the name of the interaction function
#' @param control A glsm_control object that contains the optimization settings
#'
#' @return Returns a list with initialized values of z, gamma, beta and the
initialize_glsm = function(
  vectorized_data,
  n_nodes,
  intercept,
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
        n_nodes,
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
  for(i in 1:n_nodes) {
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
    n_nodes,
    interaction,
    z
  )

  update_coefficients_info = update_coefficients_glsm(
    vectorized_data,
    y_distribution = y_distribution,
    z_regression_vector = z_regression_vector,
    initial_coefficient = NULL,
    link = link
  )
  coefficients = update_coefficients_info$coefficients

  # intercept / z mean correction
  if (intercept) {
    transformation_info = centralize_z_and_intercept(z, coefficients[1], interaction)
    z = transformation_info$z
    coefficients[1] = transformation_info$intercept
  }

  logdensity_z = compute_logdensity_z(
    interaction,
    z,
    gamma
  )

  loglike = update_coefficients_info$loglike
  y_sd = update_coefficients_info$y_sd


  hlikelihood = loglike + logdensity_z
  initialization_data = list(
    z = z,
    gamma = gamma,
    coefficients = coefficients,
    hlikelihood = hlikelihood,
    y_sd = y_sd
  )

  return(initialization_data)
}
