#' Fits a Latent Space Model
#'
#' @param x Node covariates array (n, n, p)
#' @param y Adjacency matrix
#' @param z_distribution List specifying the name and relevant information about
#' the distribution of the latent variable z
#' @param link String containing the name of the Link function
#' @param similarity String containing the name of the similarity function
#' @param n_initializations Number of initializations when random
#' initializations are considered. If 'initial_z' is not NULL, only one
#' initialization (the one given by the user) is considered
#' @param initial_z An n x d matrix containing initial values of the latent
#' variable z. The default is NULL, which then uses random initialization
#' for the models
#' @param max_iterations Maximum number of iterations for beta and Z in each
#' initialization
#' @param tolerance tolerance for an early stop of the optimization algorithm
#' @param Z_norm_threshold Truncation threshold applied to Z. If NULL, then the
#' applied threshold is set to the following equation:
#' (sqrt(plogis(0.999)) * (0.5 + (samplesize / 100)))
#' @param max_step_norm Z step size in each iteration
#' @param model_return If 'best', returns only the model with highest
#' likelihood. If 'all', returns models from all initializations
#' @param verbose If true, prints the estimation progress
#'
#' @return A LSM object containing the fitted model information
#' @export
#'
#' @examples
fit_lsm = function(
  x,
  y,
  z_distribution = list(name = "spherical_normal", dim_latent = 2),
  link = "logit",
  similarity = "inner_product",
  n_initializations = 3,
  initial_z = NULL,
  max_iterations = 30,
  tolerance = 1e-4,
  z_norm_threshold = NULL,
  max_step_norm = 0.5,
  model_return = "best",
  verbose = TRUE
) {
  n_samples = nrow(y)
  if (is.null(z_norm_threshold)) {
    z_norm_threshold = sqrt(qlogis(0.999)) * (0.5 + (n_samples / 100))
  }

  # when z is initialized, there is no reason to do several initializations
  if (!is.null(initial_z)) {
    n_initializations = 1
  }

  dim_latent = z_distribution$dim_latent
  regression_data = build_regression_data(
    n_samples,
    x,
    y
  )
  similarity_function = create_similarity_function(similarity)
  link_function = create_link_function(link)
  best_hlikelihood = -Inf
  best_model_index = NULL
  convergence_best_hlikelihood = numeric(n_initializations)
  lsm_objects_list = list()

  for (i in 1:n_initializations) {
    ### Initialization
    initialization_data = initialize_lsm(
      initial_z,
      regression_data,
      n_samples,
      dim_latent,
      z_distribution,
      link,
      similarity_function
    )
    ###
    initial_z = initialization_data$z
    initial_gamma = initialization_data$gamma
    initial_beta = initialization_data$beta
    initial_intercept = initialization_data$intercept
    initial_hlikelihood = initialization_data$hlikelihood

    ### Estimation step
    lsm_object_iteration = estimate_lsm(
      max_iterations = max_iterations,
      tolerance = tolerance,
      n_samples = n_samples,
      x = regression_data$x_regression_matrix,
      y = regression_data$y_regression_vector,
      regression_data$node_indices_matrix,
      initial_z = initial_z,
      initial_gamma = initial_gamma,
      initial_beta = initial_beta,
      initial_intercept = initial_intercept,
      initial_hlikelihood = initial_hlikelihood,
      z_distribution = z_distribution,
      link = link,
      similarity = similarity,
      z_norm_threshold = z_norm_threshold,
      max_step_norm = max_step_norm,
      n_initializations = n_initializations,
      current_initialization = i,
      verbose = verbose
    )

    eta_predictions_info = compute_eta_predictions(
      n_samples,
      x,
      lsm_object_iteration$z,
      lsm_object_iteration$beta,
      link_function,
      similarity_function
    )
    lsm_object_iteration$eta = eta_predictions_info$eta
    lsm_object_iteration$predictions = eta_predictions_info$predictions

    ### compute beta variance-covariance matrix
    beta_var = compute_beta_var(
      x = x,
      z = lsm_object_iteration$z,
      beta = lsm_object_iteration$beta,
      gamma = lsm_object_iteration$gamma,
      eta = lsm_object_iteration$eta,
      predictions = lsm_object_iteration$predictions,
      z_distribution = z_distribution,
      link = link,
      similarity = similarity
    )
    lsm_object_iteration$beta_var = beta_var
    ###

    # set metadata
    metadata = create_lsm_metadata(
      n_samples = n_samples,
      dim_latent = dim_latent,
      z_distribution = z_distribution,
      link = link,
      similarity = similarity,
      n_initializations = n_initializations,
      max_iterations = max_iterations,
      tolerance = tolerance,
      z_norm_threshold = z_norm_threshold,
      max_step_norm = max_step_norm,
      model_return = model_return
    )
    lsm_object_iteration$metadata = metadata
    class(lsm_object_iteration) = "lsm"
    ###
    lsm_objects_list[[i]] = lsm_object_iteration
    if (best_hlikelihood < lsm_object_iteration$loglike) {
      best_hlikelihood = lsm_object_iteration$hlikelihood
      best_model_index = i
    }
    convergence_best_hlikelihood[i] = best_hlikelihood
  }
  cat("\r", rep(" ", 80)) # flush line
  cat("\rLSM fitting finished!")
  if (model_return == "best") {
    lsm_object = lsm_objects_list[[best_model_index]]
    lsm_object$convergence_best_hlikelihood = convergence_best_hlikelihood
    if (any(is.na(lsm_object$beta_var))) {
      warning("The variance-covariance matrix for beta was singular.")
    }
    return(lsm_object)
  }
  if (model_return == "all") {
    return(lsm_objects_list)
  }
}
