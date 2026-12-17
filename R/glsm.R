#' Fits a Generalized Latent Space Model
#'
#' @param y Adjacency matrix
#' @param X Node covariates array (n, n, p)
#' @param intercept A flag indicating if the intercept is present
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
  intercept = TRUE,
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

  n_nodes = nrow(y)

  ### select z threshold
  if (is.null(control$z_norm_threshold)) {
    if (y_distribution == "bernoulli"){
      control$z_norm_threshold = sqrt(qlogis(0.999)) * (0.5 + (n_nodes / 100))
    }
    if (y_distribution == "poisson") {
      control$z_norm_threshold = 1.5 * sqrt(log(n_nodes))
    }
    if (y_distribution == "normal") {
      control$z_norm_threshold = 1.5 * sqrt(n_nodes / 50)
    }
  }
  ###

  ### set interaction function
  if (interaction == "nre") {
    dim_latent = 1
  }
  if ((interaction == "nre_inner_product") || (interaction == "nre_euclidean")) {
    dim_latent = dim_latent + 1
  }
  ###


  ### set link functions
  if (y_distribution == "bernoulli") {
    link = "logit"
  }
  if (y_distribution == "poisson") {
    link = "log"
  }
  if (y_distribution == "normal") {
    link = "identity"
  }
  ###


  ### create augmented X
  augmented_X = augment_X(X, intercept, n_nodes)
  ###

  ### estimate
  glsm_object = estimate_glsm(
    y = y,
    X = augmented_X,
    intercept = intercept,
    dim_latent = dim_latent,
    y_distribution = y_distribution,
    interaction = interaction,
    link = link,
    control = control,
    verbose = verbose
  )

  if (any(is.na(glsm_object$vcov))) {
    warning("The variance-covariance matrix was singular.")
  }

  if (verbose) {
    cat("\r", rep(" ", 80)) # flush line
    cat("\rGLSM fitting finished!")
  }
  ###

  ### set metadata
  if (y_distribution == "normal") {
    y_sd = glsm_object$y_sd
  } else {y_sd = NULL}
  metadata = list(
    intercept = intercept,
    n_nodes = n_nodes,
    dim_latent = dim_latent,
    y_distribution = y_distribution,
    link = link,
    interaction = interaction,
    control = control,
    covariates_names = covariates_names
  )
  ###

  ### introduce names to coefficients
  # set '(Intercept)' if intercept is present, and covariates_names to the rest
  # or 'X1', 'X2', ... 'Xk' if it is missing
  dim_aug_X = dim(augmented_X)[3]
  if (!is.null(dim_aug_X)) {
    if (intercept) {
      names(glsm_object$coefficients)[1] = "(Intercept)"
      if (dim_aug_X > 1) {
        if (is.null(covariates_names)) {
          names(glsm_object$coefficients)[2:dim_aug_X] = paste0("X", 1:(dim_aug_X - 1))
        } else {
          names(glsm_object$coefficients)[2:dim_aug_X] = covariates_names
        }
      }
    } else {
      if (is.null(covariates_names)) {
        names(glsm_object$coefficients)[1:dim_aug_X] = paste0("X", 1:dim_aug_X)
      } else {
        names(glsm_object$coefficients)[1:dim_aug_X] = covariates_names
      }
    }
  }
  ###

  glsm_object$metadata = metadata
  class(glsm_object) = "glsm"

  return(glsm_object)
}
