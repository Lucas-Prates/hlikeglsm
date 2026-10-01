#' Creates the metadata for a glsm object
#'
#' @param n_samples Sample size
#' @param dim_latent Latent dimension
#' @param y_distribution String containing the name of the distribution of y
#' @param link String containing the name of the Link function
#' @param interaction String containing the name of the interaction function
#' @param n_initializations Number of initializations
#' @param max_iterations Number of iterations for beta and Z in each
#' initialization
#' @param tolerance tolerance for an early stop of the optimization algorithm
#' @param Z_norm_threshold Truncation threshold applied to Z.
#' @param max_step_norm Z step size in each iteration
#'
#' @return A list containing the metadata information
create_glsm_metadata = function(
  n_samples,
  dim_latent,
  y_distribution,
  link,
  interaction,
  n_initializations,
  max_iterations,
  tolerance,
  z_norm_threshold,
  max_step_norm
) {
  metadata = list(
    n_samples = n_samples,
    dim_latent = dim_latent,
    y_distribution = y_distribution,
    link = link,
    interaction = interaction,
    max_iterations = max_iterations,
    tolerance = tolerance,
    n_initializations = n_initializations,
    z_norm_threshold = z_norm_threshold,
    max_step_norm = max_step_norm
  )
  return(metadata)
}
