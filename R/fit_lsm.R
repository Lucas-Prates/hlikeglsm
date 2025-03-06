#' Fits a Latent Space Model
#'
#' @param X Node covariates array (n, n, p)
#' @param Y Adjacency matrix
#' @param dim_latent latent space dimension
#' @param z_distribution List specifying the name and relevant information about
#' the distribution of the latent variable z
#' @param link Link function
#' @param similarity Similarity function
#' @param n_initializations Number of initializations
#' @param n_iterations Number of iterations for beta and Z in each
#' initialization
#' @param Z_norm_threshold Truncation threshold  applied to Z
#' @param max_step_norm Z step size in each iteration
#' @param model_return If 'best', returns only the model with highest
#' likelihood. If 'all', returns models from all initializations
#' @param verbose Debugging purposes, remove me latter :)
#'
#' @return A LSM object containing the fitted model information
#' @export
#'
#' @examples
fit_lsm = function(
  x,
  y,
  dim_latent = 2,
  z_distribution = list(name = "spherical_normal"),
  link = "logit",
  similarity = "dotproduct",
  n_initializations = 1,
  n_iterations = 10,
  z_norm_threshold = sqrt(qlogis(0.999)),
  max_step_norm = 0.5,
  model_return = "best",
  verbose = TRUE
) {
  n_samples = nrow(y)
  regression_data = build_regression_data(
    n_samples,
    x,
    y
  )
  best_hlikelihood = -Inf
  best_model_index = NULL
  trace_best_hlikelihood = numeric(n_initializations)
  lsm_objects_list = list()

  # TODO: remove this code
  #if (initialization_method == "mds") {
  #  z = cmdscale(dist(y))
  #  z_regression_vector_mds = build_z_regression_vector(
  #    n_samples,
  #    similarity,
  #    z
  #  )
  #  mds_factor_vector = seq(1 / n_initializations, 1, 1 / n_initializations)
  #}

  for (i in 1:n_initializations) {
    ### Initialization
    initialization_data = initialize_lsm(
      regression_data,
      n_samples,
      dim_latent,
      z_distribution,
      link,
      similarity
    )
    ###
    initial_z = initialization_data$z
    initial_gamma = initialization_data$gamma
    initial_beta = initialization_data$beta
    initial_intercept = initialization_data$intercept

    ### Estimation step
    lsm_object_iteration = estimate_lsm(
      n_iterations = n_iterations,
      n_samples = n_samples,
      x = regression_data$x_regression_matrix,
      y = regression_data$y_regression_vector,
      regression_data$node_indices_matrix,
      initial_z = initial_z,
      initial_gamma = initial_gamma,
      initial_beta = initial_beta,
      initial_intercept = initial_intercept,
      z_distribution = z_distribution,
      link = link,
      similarity = similarity,
      z_norm_threshold = z_norm_threshold,
      max_step_norm = max_step_norm,
      n_initializations = n_initializations,
      current_initialization = i,
      verbose = verbose
    )
    class(lsm_object_iteration) = "lsm"
    ###
    lsm_objects_list[[i]] = lsm_object_iteration
    if (best_hlikelihood < lsm_object_iteration$loglike) {
      best_hlikelihood = lsm_object_iteration$hlikelihood
      best_model_index = i
    }
    trace_best_hlikelihood[i] = best_hlikelihood
  }
  if (model_return == "best") {
    lsm_object = lsm_objects_list[[best_model_index]]
    lsm_object$trace_best_hlikelihood = trace_best_hlikelihood
    return(lsm_object)
  }
  if (model_return == "all") {
    return(lsm_objects_list)
  }
}
