#' Fits a Generalized Latent Space Model
#'
#' @param y Adjacency matrix
#' @param X Node covariates array (n, n, p)
#' @param covariates_names Array of strings containing the names of the covariates X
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
#' @param verbose If true, prints the estimation progress
#'
#' @return A GLSM object containing the fitted model information
#' @export
#'
#' @examples
glsm = function(
  y,
  X,
  covariates_names = NULL,
  y_distribution = "bernoulli",
  dim_latent = 2,
  interaction = "inner_product",
  control = glsm_control(
    z_initialization = "random",
    n_initializations = 3,
    max_iterations = 30,
    tolerance = 1e-4,
    z_norm_threshold = NULL,
    max_step_z_norm = 0.5
  ),
  verbose = TRUE
) {
  # TODO: change the nre implementation: including it in Z makes it very
  # confusing, I think it is better just to create a new argument "nre" for
  # the random effects (I need to think how to change the interaction function)
  # and so on...

  n_samples = nrow(y)
  if (is.null(control$z_norm_threshold)) {
    if (y_distribution == "bernoulli"){
      control$z_norm_threshold = sqrt(qlogis(0.999)) * (0.5 + (n_samples / 100))
    }
    if (y_distribution == "poisson") {
      control$z_norm_threshold = 1.5 * sqrt(log(n_samples))
    }
    if (y_distribution == "normal") {
      control$z_norm_threshold = 1.5 * sqrt(n_samples / 50)
    }
  }

  if (interaction == "nre") {
    dim_latent = 1
  }
  if ((interaction == "nre_inner_product") || (interaction == "nre_euclidean")) {
    dim_latent = dim_latent + 1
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


  glsm_object = estimate_glsm(
    X = X,
    y = y,
    dim_latent = dim_latent,
    y_distribution = y_distribution,
    interaction = interaction,
    link = link,
    control = control,
    verbose = verbose
  )


  if (any(is.na(glsm_object$beta_var))) {
    warning("The variance-covariance matrix for beta was singular.")
  }

  if (verbose) {
    cat("\r", rep(" ", 80)) # flush line
    cat("\rGLSM fitting finished!")
  }
  ### set metadata
  if (y_distribution == "normal") {
    y_sd = glsm_object$y_sd
  } else {y_sd = NULL}
  metadata = list(
    n_samples = n_samples,
    dim_latent = dim_latent,
    y_distribution = y_distribution,
    link = link,
    interaction = interaction,
    control = control,
    covariates_names = covariates_names
  )
  if (is.null(covariates_names)) {
    n_covariates = dim(X)[3]
    names(glsm_object$beta) = paste0("X", 1:n_covariates)
  } else {
    names(glsm_object$beta) = covariates_names
  }

  glsm_object$metadata = metadata
  class(glsm_object) = "glsm"

  return(glsm_object)
}
