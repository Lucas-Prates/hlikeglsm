#' Updates latent variable Z for a single node in LSM estimation
#'
#' @param node Node index being updated
#' @param X_offset Offset from the covariates
#' @param Y_node Target variables for the odes
#' @param Z_without_node Z values for all nodes other than the specified
#' @param Z_node_start Z value for the node
#' @param link Link function
#'
#' @return Information on the update step for Z: if the optimization
#' procedure converged, the log-likelihood and the value of the Z
update_Z_lsm = function(
  node,
  X_offset,
  Y_node,
  Z_without_node,
  Z_node_start,
  link,
  similarity
){
  update_info = list()
  #glm_model = suppressWarnings(stats::glm(
  #  Y_node ~ 0 + offset(X_offset) + Z_without_node,
  #  family = stats::binomial(link = link),
  #  start = Z_node_start
  #))
  if(similarity == "dotproduct"){
    # does not have intercept by default
    glm_model = suppressWarnings(fastglm::fastglm(
      y = Y_node, offset =  offset(X_offset), x =  Z_without_node,
      family = stats::binomial(link = link),
      start = Z_node_start
    ))
    update_info$converged = glm_model$converged
    update_info$loglike = logLik(glm_model)
    update_info$Z_node = glm_model$coefficients
  }
  else{
    stop("We currently only support model fitting for the 'dotproduct' similarity!")
  }
  return(update_info)
}

#' Updates linear effects beta and the intercept in LSM estimation
#'
#' @param X Covariates data in regression form ( (n * (n - 1) / 2), p) matrix
#' @param Y Target data in regression form (n * (n - 1) / 2) vector
#' @param Z_regression_vector Latent variable vector in regression form used as
#' offset
#' @param initial_beta Initial value for beta passed for the GLM optimizer
#' @param initial_intercept Initial value for the intercept passed for the GLM
#' optimizer
#' @param link Link function
#'
#' @return Information on the update step for beta: if the optimization
#' procedure converged, the log-likelihood and the value of the parameter
update_beta_lsm = function(
  X,
  Y,
  Z_regression_vector,
  initial_beta,
  initial_intercept,
  link
){
  glm_info = list()
  glm_model = suppressWarnings(stats::glm(
    Y ~ X + offset(Z_regression_vector),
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
  dim_beta = ncol(X)
  glm_info$beta = glm_model$coefficients[2:(dim_beta+1)]
  glm_info$converged = glm_model$converged
  glm_info$loglike = logLik(glm_model)
  glm_info$glm_object = glm_model
  return(glm_info)
}
