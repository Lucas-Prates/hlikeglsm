#' Creates a control for optimization and initialization to be used when fitting a GLSM
#'
#' @param z_initialization Either a string or an n x d matrix containing initial
#' values of the latent variable z. The default is "random", which then uses
#' random initialization for the models. Another possibility is to pass the
#' string "spectral" which performs an spectral clustering on Z based on the
#' adjacency matrix Y
#' @param n_initializations Number of initializations. Only applicable when
#' z_initialization is set as "random". Otherwise, is set as 1.
#' @param max_iterations Maximum number of iterations for beta and Z in each
#' initialization
#' @param tolerance_coef tolerance for an early stop of the optimization
#' algorithm with respect to variations in the coefficients
#' @param tolerance_hlike tolerance for an early stop of the optimization
#' algorithm with respect to variations in the h-likelihood
#' @param Z_norm_threshold Truncation threshold applied to Z. If NULL, then the
#' applied threshold is selected automatically.
#' @param max_step_z_norm Z step size in each iteration
#'
#' @return A GLSM object containing the fitted model information
#' @export
#'
#' @examples
glsm_control = function(
  z_initialization = "random",
  n_initializations = 3,
  max_iterations = 30,
  tolerance_coef = 1e-4,
  tolerance_hlike = 1e-4,
  z_norm_threshold = NULL,
  max_step_z_norm = 0.5
) {

  if (z_initialization != "random") {
    warning("Argument 'n_initializations' was set to 1 since 'z_initialization' is not random.")
    n_initializations = 1
  }

  control = list(
    n_initializations = n_initializations,
    z_initialization = z_initialization,
    max_iterations = max_iterations,
    tolerance_coef = tolerance_coef,
    tolerance_hlike = tolerance_hlike,
    z_norm_threshold = z_norm_threshold,
    max_step_z_norm = max_step_z_norm
  )
  class(control) = "glsm_control"
  return(control)
}
