#' Fits a Latent Space Model
#'
#' @param X Node covariates array (n, n, p)
#' @param Y Adjacency matrix
#' @param dim_latent latent space dimension
#' @param link Link function
#' @param similarity Similarity function
#' @param initialization_method Initialization method for beta and Z
#' @param n_initializations Number of initializations
#' @param n_iterations Number of iterations for beta and Z in each initialization
#' @param Z_initialization_sd Standard deviation for the initialization of Z
#' @param Z_norm_threshold Truncation threshold  applied to Z
#' @param max_step_norm Z step size in each iteration
#' @param model_return If 'best', returns only the model with highest
#' likelihood. If 'all', returns models from all initializations
#' @param verbose Debbugging purposes, remove me latter :)
#'
#' @return A LSM object containing the fitted model information
#' @export
#'
#' @examples
fit_lsm = function(
  X,
  Y,
  dim_latent = 2,
  link = "logit",
  similarity = "dotproduct",
  initialization_method = "random",
  n_initializations = 1,
  n_iterations = 10,
  Z_initialization_sd = runif(n_initializations, 0.1, 1), # Z's are initialized with a MVN(0, sd)
  Z_norm_threshold = sqrt(qlogis(0.999)),
  max_step_norm = 0.5,
  model_return = "best",
  verbose = TRUE
){
  n_samples = nrow(Y)
  regression_data = build_regression_data(
    n_samples,
    X,
    Y
  )
  best_loglike = -Inf
  best_model_index = NULL
  trace_best_loglike = numeric(n_initializations)
  lsm_objects_list = list()

  if(initialization_method == "mds"){
    Z = cmdscale(dist(Y))
    Z_regression_vector_mds = build_Z_regression_vector(n_samples, similarity, Z)
    mds_factor_vector = seq(1 / n_initializations, 1, 1 / n_initializations)
  }

  for(i in 1:n_initializations){

    ### Initialization
    if(initialization_method == "random"){
      Z = matrix(
        rnorm(
          n_samples * dim_latent,
          0,
          Z_initialization_sd
        ),
      nrow = n_samples)
      Z_regression_vector = build_Z_regression_vector(n_samples, similarity, Z)

    }

    # initialize regression parameters by estimation
    if(initialization_method == "mds"){
      mds_factor = mds_factor_vector[i]
      Z_regression_vector = mds_factor * Z_regression_vector_mds
    }
    update_beta_info = update_beta_lsm(
      X = regression_data$X_regression_matrix,
      Y = regression_data$Y_regression_vector,
      Z_regression_vector = Z_regression_vector,
      initial_beta = NULL,
      initial_intercept = NULL,
      link = link
    )
    intercept = update_beta_info$intercept
    beta = update_beta_info$beta

    ###

    ### Estimation step
    lsm_object_iteration = estimate_lsm(
      n_iterations = n_iterations,
      n_samples = n_samples,
      X = regression_data$X_regression_matrix,
      Y = regression_data$Y_regression_vector,
      regression_data$node_indices_matrix,
      initial_Z = Z,
      initial_beta = beta,
      initial_intercept = intercept,
      link = link,
      similarity = similarity,
      Z_norm_threshold = Z_norm_threshold,
      max_step_norm = max_step_norm,
      n_initializations = n_initializations,
      current_initialization = i,
      verbose = verbose
    )
    class(lsm_object_iteration) = "lsm"
    ###
    lsm_objects_list[[i]] = lsm_object_iteration
    if(best_loglike < lsm_object_iteration$loglike){
      best_loglike = lsm_object_iteration$loglike
      best_model_index = i
    }
    trace_best_loglike[i] = best_loglike
  }
  if(model_return == "best"){
    lsm_object = lsm_objects_list[[best_model_index]]
    lsm_object$trace_best_loglike = trace_best_loglike
    return(lsm_object)
  }
  if(model_return == "all"){
    return(lsm_objects_list)
  }
}
