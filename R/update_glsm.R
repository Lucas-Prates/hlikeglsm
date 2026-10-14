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
  beta,
  intercept,
  y_distribution,
  control,
  link,
  interaction,
  y_sd
) {
  update_info = list()
  n_samples = length(y_node)
  dim_beta = length(beta)

  z_without_node = z[-node, ]
  z_node_start = z[node, ]

  # the final z node is the start point if the update fails!
  final_z_node = z_node_start

  dim_latent = length(z_node_start)
  if (dim_beta > 0) {
    x_offset = x_node %*% c(intercept, beta)
  } else {
    x_offset = x_node %*% c(intercept, beta)
  }
  if (interaction == "inner_product") {
    # does not have intercept by default
    #glm_model = suppressWarnings(stats::glm(
    #  y_node ~ 0 + offset(x_offset) + z_without_node,
    #  family = stats::binomial(link = link),
    #  start = z_node_start
    #))
    if (dim_latent == 1) {
      z_without_node = matrix(z_without_node, ncol = 1)
    }
    if (y_distribution == "bernoulli") {
      family_function = stats::binomial
    }
    if (y_distribution == "poisson") {
      family_function = stats::poisson
    }
    if (y_distribution == "normal") {
      family_function = stats::gaussian
    }

    glm_model = suppressWarnings(
      fastglm::fastglm(
        y = y_node, offset =  offset(x_offset), x =  z_without_node,
        family = family_function(link = link),
        start = z_node_start
      )
    )

    update_info$converged = glm_model$converged
    update_info$loglike = logLik(glm_model)
    z_node = glm_model$coefficients


  } else {
    if (is.null(y_sd)) {y_sd = 1}
    nlopt_result = estimate_node_z(
      node,
      x_offset,
      y_node,
      z,
      interaction,
      y_distribution,
      dim_latent,
      n_samples,
      control$z_norm_threshold,
      gamma,
      y_sd
    )
    z_node = nlopt_result$solution
    update_info$converged = nlopt_result$converged
    update_info$loglike = -nlopt_result$objective_value
  }

  # applies other optimization restrictions to avoid numerical problems
  update_info$update_flag = FALSE
  MINIMUM_STEP_SIZE = 1e-4
  norm_diff = norm(z_node - z_node_start, "2")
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


#' Updates linear effects beta and the intercept in glsm estimation
#'
#' @param vectorized_x Covariates data in vectorization form ( (n * (n - 1) / 2), p) matrix
#' @param vectorized_y Target data in vectorized form (n * (n - 1) / 2) vector
#' @param z_regression_vector Latent variable vector in regression form used as
#' offset
#' @param initial_beta Initial value for beta passed for the GLM optimizer
#' @param initial_intercept Initial value for the intercept passed for the GLM
#' optimizer
#' @param link Link function
#'
#' @return Information on the update step for beta: if the optimization
#' procedure converged, the log-likelihood and the value of the parameter
update_beta_glsm = function(
  vectorized_data,
  y_distribution = y_distribution,
  z_regression_vector,
  initial_beta,
  initial_intercept,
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

  glm_model = suppressWarnings(stats::glm(
    vectorized_data$y ~ 0 + vectorized_data$x + offset(z_regression_vector),
    family = family_function(link = link),
    start = c(initial_intercept, initial_beta)
  ))

  glm_model$model = NULL
  glm_model$y = NULL
  #glm_model = suppressWarnings(fastglm::fastglm(
  #  y = Y, x = X, offset = offset(Z_regression_vector),
  #  family = stats::binomial(link = link),
  #  start = c(initial_intercept, initial_beta)
  #))
  glm_info$intercept = glm_model$coefficients[1]
  dim_beta = ncol(vectorized_data$x) - 1
  glm_info$beta = glm_model$coefficients[2:(dim_beta + 1)]
  glm_info$converged = glm_model$converged
  glm_info$loglike = logLik(glm_model)
  if (y_distribution == "normal") {
    glm_info$y_sd = sqrt(glm_model$deviance / glm_model$df.residual)
  }
  return(glm_info)
}

#' Updates the parameters gamma of the distribution of z

#' @param interaction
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
