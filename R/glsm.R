#' Fits a Generalized Latent Space Model
#'
#' @param y Adjacency matrix
#' @param X Node covariates array (n, n, p)
#' @param intercept A flag indicating if the intercept is present
#' @param random_effects A flag indicating if random effects are present
#' @param covariates_names Array of strings containing the names of the covariates X
#' @param y_distribution String containing the name of the distribution of y
#' @param dim_similarity Latent dimension of z used in the similarity.
#' @param similarity String containing the name of the similarity function.
#' Available similarity functions are: ("inner_product", "euclidean").
#' @param glsm_control An object of the 'glsm_control' class that provides the
#' settings of the optimization: 'z_initialization' chooses the initialization
#' method for the latent variables; 'n_initializations' the number of
#' initializations used to fit and choose the best model; 'max_iterations' the
#' maximum number of iterations per initialization; 'tolerance_coef' the
#' threshold to stop with respect to the coefficient norm; tolerance_hlike' the
#' threshold to stop with respect to the h-likelihood; 'z_norm_threshold' the
#' upper bound on the values of the latent variables; 'max_step_z_norm' how much
#' each value of z can move per iteration of the algorithm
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
  random_effects = FALSE,
  covariates_names = NULL,
  y_distribution = "bernoulli",
  dim_similarity = 2,
  similarity = "inner_product",
  control = glsm_control(
    z_initialization = "random",
    n_initializations = 3,
    max_iterations = 30,
    tolerance_coef = 1e-4,
    tolerance_hlike = 1e-4,
    z_norm_threshold = NULL,
    max_step_z_norm = 0.5
  ),
  verbose = TRUE
) {

  if ((similarity == "")||(is.null(similarity))) {
    similarity = NULL
    dim_similarity = 0
  }

  # TODO: implement validation
  # validate_glsm(y, X, intercept, random_effects, y_distribution, dim_latent, interaction, verbose)
  # validate_control(control)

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

  # sets latent information
  latent_info = parse_latent_information(random_effects, similarity, dim_similarity)
  interaction = latent_info$interaction
  dim_latent = latent_info$dim_latent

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
  glsm_object$nre = NULL
  glsm_object$z_similarity = NULL
  if (random_effects) {
    glsm_object$nre = glsm_object$z[, 1]
    if (!is.null(similarity)) {
      glsm_object$z_similarity = glsm_object$z[, 2:dim_latent]
    }
  }
  if (!is.null(similarity)) {
    if (!random_effects) {
      glsm_object$z_similarity = glsm_object$z[, 1:dim_similarity]
    }
  }
  glsm_object$dim_latent = dim_latent
  glsm_object$dim_similarity = dim_similarity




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
    random_effects = random_effects,
    n_nodes = n_nodes,
    dim_similarity = dim_similarity,
    dim_latent = dim_latent,
    y_distribution = y_distribution,
    link = link,
    interaction = interaction,
    similarity = similarity,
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
