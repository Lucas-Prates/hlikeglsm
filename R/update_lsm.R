#' Updates latent variable z for a single node in LSM estimation
#'
#' @param node Node index being updated
#' @param x_offset Offset from the covariates
#' @param y_node Target variables for the odes
#' @param z_without_node z values for all nodes other than the specified
#' @param z_node_start z value for the node
#' @param z_distribution List containing the information about the distribution
#' of z
#' @param z_norm_threshold Threshold for the norm of latent variables z
#' @param gamma Parameter of the distribution of z
#' @param link Link function
#' @param similarity Similarity function
#'
#' @import mclust
#'
#' @return Information on the update step for Z: if the optimization
#' procedure converged, the log-likelihood and the value of the Z
update_z_lsm = function(
  node,
  x_node,
  y_node,
  z_without_node,
  z_node_start,
  gamma,
  beta,
  intercept,
  z_distribution,
  z_norm_threshold,
  link,
  similarity
) {
  update_info = list()
  n_samples = length(y_node)
  dim_beta = length(beta)
  dim_latent = length(z_node_start)
  if (dim_beta > 0) {
    x_offset = x_node %*% c(intercept, beta)
  } else {
    x_offset = x_node %*% c(intercept, beta)
  }
  if (similarity == "inner_product") {
    # does not have intercept by default
    #glm_model = suppressWarnings(stats::glm(
    #  y_node ~ 0 + offset(x_offset) + z_without_node,
    #  family = stats::binomial(link = link),
    #  start = z_node_start
    #))
    glm_model = suppressWarnings(
      fastglm::fastglm(
        y = y_node, offset =  offset(x_offset), x =  z_without_node,
        family = stats::binomial(link = link),
        start = z_node_start
      )
    )
    update_info$converged = glm_model$converged
    update_info$loglike = logLik(glm_model)
    z_node = glm_model$coefficients
  } else if (similarity == "euclidean_norm") {
    link_function = create_link_function(link)
    similarity_function = create_similarity_function(similarity)

    # optim_result = optim(
    #   par = z_node_start,
    #   fn = hlike_z_node_fun,
    #   #gr = hlike_z_node_grad,
    #   method = "L-BFGS-B",
    #   lower = rep(-z_norm_threshold, dim_latent),
    #   upper = rep(z_norm_threshold, dim_latent),
    #   control = list(fnscale = -1),
    #   ### function arguments
    #   x_offset = x_offset,
    #   y_node = y_node,
    #   z_without_node = z_without_node,
    #   z_distribution = z_distribution,
    #   gamma = gamma,
    #   link_function = link_function,
    #   similarity = similarity
    # )
    #z_node = optim_result$par
    #update_info$converged = optim_result$convergence
    #update_info$loglike = optim_result$value
    z_node_start_norm = norm(z_node_start, "2")
    if (z_node_start_norm > z_norm_threshold) {
      z_node_start = 0.99 * (z_node_start / z_node_start_norm)
    }
    optim_result = nloptr::nloptr(
      x0 = z_node_start,
      eval_f = hlike_z_node_fun,
      eval_grad_f = hlike_z_node_grad,
      lb = rep(-z_norm_threshold, dim_latent),
      ub = rep(z_norm_threshold, dim_latent),
      opts = list(
        "algorithm" = "NLOPT_LD_LBFGS",
        "maxeval" = 400,
        "xtol_rel" = 1.0e-7
      ),
      ### function arguments
      x_offset = x_offset,
      y_node = y_node,
      z_without_node = z_without_node,
      z_distribution = z_distribution,
      gamma = gamma,
      link_function = link_function,
      similarity = similarity,
      scale = -1
    )
    z_node = optim_result$solution
    update_info$converged = optim_result$status
    update_info$loglike = optim_result$objective
    #optim_result = nloptr::auglag(
    #  x0 = z_node_start,
    #  fn = hlike_z_node_fun,
    #  gr = hlike_z_node_grad,
    #  hin = h_like_inequality,
    #  hinjac = h_like_inequality_grad,
    #  lower = rep(-z_norm_threshold, dim_latent),
    #  upper = rep(z_norm_threshold, dim_latent),
    #  localsolver = "LBFGS",
    #  control = list(
    #    "maxeval" = 1000,
    #    "xtol_rel" = 1.0e-7
    #  ),
    #  ### function arguments
    #  x_offset = x_offset,
    #  y_node = y_node,
    #  z_without_node = z_without_node,
    #  z_distribution = z_distribution,
    #  gamma = gamma,
    #  link_function = link_function,
    #  similarity = similarity,
    #  scale = -1
    #)
    #z_node = optim_result$par
    #update_info$converged = optim_result$convergence
    #update_info$loglike = optim_result$value

  } else {
    stop(
      "We currently only support model fitting for the 'inner_product' and
      'euclidean_norm' similarities!"
    )
  }
  update_info$z_node = z_node
  return(update_info)
}

#' Updates linear effects beta and the intercept in LSM estimation
#'
#' @param x Covariates data in regression form ( (n * (n - 1) / 2), p) matrix
#' @param y Target data in regression form (n * (n - 1) / 2) vector
#' @param z_regression_vector Latent variable vector in regression form used as
#' offset
#' @param initial_beta Initial value for beta passed for the GLM optimizer
#' @param initial_intercept Initial value for the intercept passed for the GLM
#' optimizer
#' @param link Link function
#'
#' @return Information on the update step for beta: if the optimization
#' procedure converged, the log-likelihood and the value of the parameter
update_beta_lsm = function(
  x,
  y,
  z_regression_vector,
  initial_beta,
  initial_intercept,
  link
) {
  glm_info = list()
  glm_model = suppressWarnings(stats::glm(
    y ~ 0 + x + offset(z_regression_vector),
    family = stats::binomial(link = link),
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
  dim_beta = ncol(x) - 1
  glm_info$beta = glm_model$coefficients[2:(dim_beta + 1)]
  glm_info$converged = glm_model$converged
  glm_info$loglike = logLik(glm_model)
  glm_info$glm_object = glm_model
  return(glm_info)
}

#' Updates the parameters gamma of the distribution of z

#' @param old_gamma The value of gamma on the previous iteration
#' @param z_distribution List containing the information about the distribution
#' of z
#' @param z Latent variables matrix
update_gamma_lsm = function(
  old_gamma,
  z_distribution,
  z
) {
  gamma = list()
  if (z_distribution$name == "spherical_normal") {
    # TODO: check this tolerance
    epsilon = 1e-3
    gamma$sd = max(sd(z), epsilon)
  }
  if (z_distribution$name == "gmm") {
    gamma = mclust::Mclust(z, G = z_distribution$n_groups, verbose = FALSE)
  }
  updated_gamma_info = list(gamma = gamma)
  return(updated_gamma_info)
}
