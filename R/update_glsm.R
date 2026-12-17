#' Updates latent variable z for a single node in glsm estimation
#'
#' @param node Node index being updated
#' @param x_offset Offset from the covariates
#' @param y_node Target variables for the odes
#' @param z z values for all nodes
#' @param y_distribution String containing the name of the distribution of y
#' @param z_norm_threshold Threshold for the norm of latent variables z
#' @param gamma Parameter of the distribution of z
#' @param link Link function
#' @param interaction interaction function
#'
#' @return Information on the update step for Z: if the optimization
#' procedure converged, the log-likelihood and the value of the Z
update_z_glsm = function(
  node,
  x_node,
  y_node,
  z,
  gamma,
  coefficients,
  y_distribution,
  control,
  link,
  interaction,
  y_sd
) {
  update_info = list()
  n_nodes = length(y_node)
  dim_beta = length(beta)

  z_without_node = z[-node, ]
  z_node_start = z[node, ]

  # the final z node is the start point if the update fails!
  final_z_node = z_node_start

  dim_latent = length(z_node_start)

  if (length(coefficients) == 0) {
    n_pairs = choose(n_nodes, 2)
    # we create this 0 vector to avoid sub-indexing non-vectors in c++
    x_offset = rep(0, n_pairs)
  }
  if (length(coefficients) == 1) {
    x_offset = x_node * coefficients
  }
  if (length(coefficients) > 1) {
    x_offset = x_node %*% coefficients
  }

  if (is.null(y_sd)) {y_sd = 1}
  nlopt_result = estimate_node_z(
    node,
    x_offset,
    y_node,
    z,
    interaction,
    y_distribution,
    dim_latent,
    n_nodes,
    control$z_norm_threshold,
    gamma,
    y_sd
  )
  z_node = nlopt_result$solution
  update_info$converged = nlopt_result$converged
  update_info$loglike = -nlopt_result$objective_value

  # applies other optimization restrictions to avoid numerical problems
  update_info$update_flag = FALSE
  MINIMUM_STEP_SIZE = 1e-4
  norm_diff = norm(z_node - z_node_start, "2")
  delta_z = 0
  if (norm_diff > MINIMUM_STEP_SIZE) {
      delta_z = min(control$max_step_z_norm, norm_diff) * (
        (z_node - z_node_start) / norm_diff
    )
  }
  z_node = z_node + delta_z

  # if all flags are true, final z node is updated
  if (update_info$converged) {
    if (!is.na(update_info$loglike) && (update_info$loglike != Inf)) {
      if (!any(is.na(z_node))) {
        final_z_node = z_node
        if (norm(z_node, "2") < control$z_norm_threshold) {
          update_info$update_flag = TRUE
        }
      }
    }
  }

  update_info$z_node = final_z_node
  return(update_info)
}


#' Updates coefficients glsm estimation
#'
#' @param vectorized_data List containing the y and X in vectorized form
#' @param y_distribution String describing the distribution of y
#' @param z_regression_vector Latent variable vector in regression form used as
#' offset
#' @param initial_coefficient Initial value for beta passed for the GLM optimizer
#' optimizer
#' @param link Link function
#'
#' @return Information on the update step for beta: if the optimization
#' procedure converged, the log-likelihood and the value of the parameter
update_coefficients_glsm = function(
  vectorized_data,
  y_distribution = y_distribution,
  z_regression_vector,
  initial_coefficient,
  link
) {
  glm_info = list()

  if (y_distribution == "bernoulli") {
    family_function = stats::binomial
  }
  if (y_distribution == "poisson") {
      family_function = stats::poisson
  }
  if (y_distribution == "normal") {
    family_function = stats::gaussian
  }

  if (!vectorized_data$is_x_null) {
    glm_model = suppressWarnings(stats::glm(
      vectorized_data$y ~ 0 + vectorized_data$x + offset(z_regression_vector),
      family = family_function(link = link),
      start = initial_coefficient
    ))
  } else {
    glm_model = suppressWarnings(stats::glm(
      vectorized_data$y ~ 0 + offset(z_regression_vector),
      family = family_function(link = link)
    ))
  }


  glm_model$model = NULL
  glm_model$y = NULL
  glm_info$coefficients = glm_model$coefficients
  if (length(glm_info$coefficients) == 0) {
    glm_info$coefficients = NULL
  }
  glm_info$converged = glm_model$converged
  glm_info$loglike = logLik(glm_model)
  if (y_distribution == "normal") {
    glm_info$y_sd = sqrt(glm_model$deviance / glm_model$df.residual)
  }
  return(glm_info)
}

#' Updates the parameters gamma of the distribution of z

#' @param interaction Name of the interaction function
#' @param z Latent variables matrix
update_gamma_glsm = function(
  interaction,
  z
) {
  gamma = list()
  MIN_SD = 1e-3
  dim_latent = ncol(z)
  if ((interaction == "nre_inner_product") || (interaction == "nre_euclidean")) {
    gamma$nre_sd = max(sd(z[, 1]), MIN_SD)
    gamma$sd = max(sd(z[, 2:dim_latent]), MIN_SD)
  } else if (interaction == "nre") {
    gamma$nre_sd = max(sd(z), MIN_SD)
  } else {
    gamma$sd = max(sd(z), MIN_SD)
  }
  return(gamma)
}
