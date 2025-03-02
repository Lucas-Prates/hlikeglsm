#' Updates latent variable z for a single node in LSM estimation
#'
#' @param node Node index being updated
#' @param x_offset Offset from the covariates
#' @param y_node Target variables for the odes
#' @param z_without_node z values for all nodes other than the specified
#' @param z_node_start z value for the node
#' @param link Link function
#'
#' @return Information on the update step for Z: if the optimization
#' procedure converged, the log-likelihood and the value of the Z
update_z_lsm = function(
  node,
  x_offset,
  y_node,
  z_without_node,
  z_node_start,
  link,
  similarity
) {
  update_info = list()
  #glm_model = suppressWarnings(stats::glm(
  #  y_node ~ 0 + offset(x_offset) + z_without_node,
  #  family = stats::binomial(link = link),
  #  start = z_node_start
  #))
  if (similarity == "dotproduct") {
    # does not have intercept by default
    glm_model = suppressWarnings(
      fastglm::fastglm(
        y = y_node, offset =  offset(x_offset), x =  z_without_node,
        family = stats::binomial(link = link),
        start = z_node_start
      )
    )
    update_info$converged = glm_model$converged
    update_info$loglike = logLik(glm_model)
    update_info$z_node = glm_model$coefficients
  } else {
    stop(
      "We currently only support model fitting for the 'dotproduct' similarity!"
    )
  }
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
