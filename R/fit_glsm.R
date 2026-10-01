#' Fits a Latent Space Model
#'
#' @param x Node covariates array (n, n, p)
#' @param y Adjacency matrix
#' @param y_distribution String containing the name of the distribution of y
#' @param dim_latent Latent dimension of z. If node random effects are included,
#' it is considered as the dimension of the non nre part.
#' @param interaction String containing the name of the interaction function.
#' Available interaction functions are: ("inner_product", "euclidean", "nre",
#' "nre_inner_product", "nre_euclidean"). Notice "nre" stands for "node random
#' effects", and the latent dimension is forced to be 1 in this case. When
#' "nre_inner_product" and "nre_euclidean" are specified, the latent dimension
#' will be dim_latent + 1, where the first coordinate are associated to the
#' random effects.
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
#' applied threshold is selected automatically.
#' @param max_step_norm Z step size in each iteration
#' @param verbose If true, prints the estimation progress
#'
#' @return A GLSM object containing the fitted model information
#' @export
#'
#' @examples
fit_glsm = function(
  x,
  y,
  y_distribution = "bernoulli",
  dim_latent = 2,
  interaction = "inner_product",
  n_initializations = 3,
  z_initialization = "random",
  max_iterations = 30,
  tolerance = 1e-4,
  z_norm_threshold = NULL,
  max_step_norm = 0.5,
  verbose = TRUE
) {
  # TODO: introduce a covariates_names argument for printing purposes
  # TODO: change the nre implementation: including it in Z makes it very
  # confusing, I think it is better just to create a new argument "nre" for
  # the random effects (I need to think how to change the interaction function)
  # and so on...

  n_samples = nrow(y)
  if (is.null(z_norm_threshold)) {
    if (y_distribution == "bernoulli"){
      z_norm_threshold = sqrt(qlogis(0.999)) * (0.5 + (n_samples / 100))
    }
    if (y_distribution == "poisson") {
      z_norm_threshold = 1.5 * sqrt(log(n_samples))
    }
    if (y_distribution == "normal") {
      z_norm_threshold = 1.5 * sqrt(n_samples / 50)
    }
  }

  if (interaction == "nre") {
    dim_latent = 1
  }
  if ((interaction == "nre_inner_product") || (interaction == "nre_euclidean")) {
    dim_latent = dim_latent + 1
  }

  regression_data = vectorize_xy(
    n_samples,
    x,
    y
  )

  best_hlikelihood = -Inf
  best_model = NULL
  random_init_flag = FALSE
  if (is.character(z_initialization)) {
    if (z_initialization == "random") {
      random_init_flag = TRUE
    }
  }

  # currently, we only support canonical links
  if (y_distribution == "bernoulli") {
    link = "logit"
  }
  if (y_distribution == "poisson") {
    link = "log"
  }
  if (y_distribution == "normal") {
    link = "identity"
  }

  for (i in 1:n_initializations) {
    ### Initialization
    # At the first initialization or when the randomized initialization is
    # chosen, we must initialize. Otherwise, the initialization will always
    # be the same
    if ((random_init_flag) || (i == 1)) {
      initialization_data = initialize_glsm(
        z_initialization,
        y,
        regression_data,
        n_samples,
        dim_latent,
        y_distribution,
        link,
        interaction,
        z_norm_threshold
      )
      initial_z = initialization_data$z
      initial_gamma = initialization_data$gamma
      initial_beta = initialization_data$beta
      initial_intercept = initialization_data$intercept
      initial_hlikelihood = initialization_data$hlikelihood
      initial_y_sd = initialization_data$y_sd
    }
    ###

    ### Estimation step
    glsm_object_iteration = estimate_glsm(
      max_iterations = max_iterations,
      tolerance = tolerance,
      n_samples = n_samples,
      x = regression_data$vectorized_x,
      y = regression_data$vectorized_y,
      regression_data$node_indices_matrix,
      initial_z = initial_z,
      initial_gamma = initial_gamma,
      initial_beta = initial_beta,
      initial_intercept = initial_intercept,
      initial_hlikelihood = initial_hlikelihood,
      y_distribution = y_distribution,
      link = link,
      interaction = interaction,
      z_norm_threshold = z_norm_threshold,
      max_step_norm = max_step_norm,
      n_initializations = n_initializations,
      current_initialization = i,
      initial_y_sd,
      verbose = verbose
    )



    ### update best model
    if (best_hlikelihood < glsm_object_iteration$hlikelihood) {
      best_hlikelihood = glsm_object_iteration$hlikelihood
      best_model = glsm_object_iteration
    }
    ###
  }
  if (verbose) {
    cat("\r", rep(" ", 80)) # flush line
    cat("\rGLSM parameters fitting finished!")
    cat("\rGLSM Computing variance-covariance matrix...")
  }

  ###
  # Compute variance-covariance matrix and predictions
  # only for the best model

  ### set metadata
  metadata = create_glsm_metadata(
    n_samples = n_samples,
    dim_latent = dim_latent,
    y_distribution = y_distribution,
    link = link,
    interaction = interaction,
    n_initializations = n_initializations,
    max_iterations = max_iterations,
    tolerance = tolerance,
    z_norm_threshold = z_norm_threshold,
    max_step_norm = max_step_norm
  )
  best_model$metadata = metadata
  class(best_model) = "glsm"
  ###
  if (y_distribution == "normal") {
    y_sd = best_model$y_sd
  } else {y_sd = NULL}
  beta_var = compute_beta_var(
    x = x,
    z = best_model$z,
    intercept = best_model$intercept,
    beta = best_model$beta,
    gamma = best_model$gamma,
    y_distribution = y_distribution,
    interaction = interaction,
    y_sd = y_sd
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
