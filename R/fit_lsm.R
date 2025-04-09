#' Fits a Latent Space Model
#'
#' @param x Node covariates array (n, n, p)
#' @param y Adjacency matrix
#' @param z_distribution List specifying the name and relevant information about
#' the distribution of the latent variable z
#' @param link String containing the name of the Link function
#' @param similarity String containing the name of the similarity function
#' @param n_initializations Number of initializations
#' @param z_initialization Either a string or an n x d matrix containing initial
#' values of the latent variable z. The default is "random", which then uses
#' random initialization for the models. Another possibility is to pass the
#' string "spectral" which performs an spectral clustering on Z based on the
#' adjacency matrix Y
#' @param max_iterations Maximum number of iterations for beta and Z in each
#' initialization
#' @param tolerance tolerance for an early stop of the optimization algorithm
#' @param Z_norm_threshold Truncation threshold applied to Z. If NULL, then the
#' applied threshold is set to the following equation:
#' (sqrt(plogis(0.999)) * (0.5 + (n_samples / 100)))
#' @param max_step_norm Z step size in each iteration
#' @param var_type A string stating the type of variance-covariance matrix.
#' There are two possibilities: ("optimistic", "asymp_exact"). The "optimistic"
#' type is the default and returns a matrix that is computed in O(n_samples^2)
#' but creates confidence intervals that are shorter than the true one for the
#' given confidence level. The "asymp_exact" computes the asymptotically exact
#' variance-covariance, but it takes O(n_samples^3) and might be unfeasible
#' for larger datasets.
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
  z_initialization = "random",
  max_iterations = 30,
  tolerance = 1e-4,
  z_norm_threshold = NULL,
  max_step_norm = 0.5,
  var_type = "optimistic",
  verbose = TRUE
) {
  n_samples = nrow(y)
  if (is.null(z_norm_threshold)) {
    z_norm_threshold = sqrt(qlogis(0.999)) * (0.5 + (n_samples / 100))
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
  best_model = NULL
  random_init_flag = FALSE
  if (is.character(z_initialization)) {
    if (z_initialization == "random") {
      random_init_flag = TRUE
    }
  }

  for (i in 1:n_initializations) {
    ### Initialization
    # At the first initialization or when the randomized initialization is
    # chosen, we must initialize. Otherwise, the initialization will always
    # be the same
    if ((random_init_flag) || (i == 1)) {
      initialization_data = initialize_lsm(
        z_initialization,
        y,
        regression_data,
        n_samples,
        dim_latent,
        z_distribution,
        link,
        similarity_function
      )
      initial_z = initialization_data$z
      initial_gamma = initialization_data$gamma
      initial_beta = initialization_data$beta
      initial_intercept = initialization_data$intercept
      initial_hlikelihood = initialization_data$hlikelihood
    }
    ###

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

    ### set metadata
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
      var_type = var_type
    )
    lsm_object_iteration$metadata = metadata
    class(lsm_object_iteration) = "lsm"
    ###

    ### update best model
    if (best_hlikelihood < lsm_object_iteration$hlikelihood) {
      best_hlikelihood = lsm_object_iteration$hlikelihood
      best_model = lsm_object_iteration
    }
    ###
  }
  if (verbose) {
    cat("\r", rep(" ", 80)) # flush line
    cat("\rLSM parameters fitting finished!")
    cat("\rLSM Computing variance-covariance matrix...")
  }

  ###
  # Compute variance-covariance matrix and predictions
  # only for the best model
  eta_predictions_info = compute_eta_predictions(
    n_samples,
    x,
    best_model$z,
    best_model$beta,
    link_function,
    similarity_function
  )
  best_model$predictions = eta_predictions_info$predictions
  beta_var = compute_beta_var(
    x = x,
    z = best_model$z,
    beta = best_model$beta,
    gamma = best_model$gamma,
    eta = eta_predictions_info$eta,
    predictions = best_model$predictions,
    z_distribution = z_distribution,
    link = link,
    similarity = similarity,
    var_type = var_type
  )

  best_model$beta_var = beta_var
  ###

  if (any(is.na(best_model$beta_var))) {
    warning("The variance-covariance matrix for beta was singular.")
  }
  if (verbose) {
    cat("\r", rep(" ", 80)) # flush line
    cat("\rLSM fitting finished!")
  }
  return(best_model)
}
