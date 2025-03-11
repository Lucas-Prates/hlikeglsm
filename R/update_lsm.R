#' Updates latent variable z for a single node in LSM estimation
#'
#' @param node Node index being updated
#' @param x_offset Offset from the covariates
#' @param y_node Target variables for the odes
#' @param z_without_node z values for all nodes other than the specified
#' @param z_node_start z value for the node
#' @param z_distribution List containing the information about the distribution
#' of z
#' @param gamma Parameter of the distribution of z
#' @param link Link function
#' @param similarity Similarity function
#'
#' @return Information on the update step for Z: if the optimization
#' procedure converged, the log-likelihood and the value of the Z
update_z_lsm = function(
  node,
  x_node,
  y_node,
  z,
  gamma,
  beta,
  intercept,
  z_distribution,
  link,
  similarity
) {
  update_info = list()
  n_samples = length(y_node)
  #glm_model = suppressWarnings(stats::glm(
  #  y_node ~ 0 + offset(x_offset) + z_without_node,
  #  family = stats::binomial(link = link),
  #  start = z_node_start
  #))
  if (similarity == "inner_product") {
    # does not have intercept by default
    z_without_node = z[-node, ]
    z_node_start = z[node, ]
    dim_beta = length(beta)
    if (dim_beta > 1) {
      x_offset = x_node %*% beta + intercept
    } else {
      x_offset = x_node * beta + intercept
    }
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
  } else if (similarity == "euclidian_norm") {
    print("TODO: implement this!")
  } else {
    stop(
      "We currently only support model fitting for the 'inner_product'
      similarity!"
    )
  }
  if (z_distribution$name == "spherical_normal") {
    sigma2 = gamma$sd ^ 2
    weight = n_samples / (n_samples + (1 / sigma2))
    z_node = weight * z_node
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
    y ~ x + offset(z_regression_vector),
    family = stats::binomial(link = link),
    start = c(initial_intercept, initial_beta)
  ))
  glm_model$model = NULL
  glm_model$y = NULL
  #if((!is.null(initial_beta))&&(!is.null(beta))){
  #  glm_model = suppressWarnings(fastglm::fastglm(
  #    y = Y, x = X, offset = offset(Z_regression_vector),
  #    family = stats::binomial(link = link),
  #    start = c(initial_intercept, initial_beta)
  #  ))
  #}
  #glm_model = suppressWarnings(fastglm::fastglm(
  #  y = Y, x = X, offset = offset(Z_regression_vector),
  #  family = stats::binomial(link = link),
  #  start = c(initial_intercept, initial_beta)
  #))
  glm_info$intercept = glm_model$coefficients[1]
  dim_beta = ncol(x)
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
  if (z_distribution$name == "spherical_normal") {
    gamma = list()
    gamma$sd = sd(z)
  }
  updated_gamma_info = list(gamma = gamma)
  return(updated_gamma_info)
}
