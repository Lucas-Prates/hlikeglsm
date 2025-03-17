#' Creates the metadata for a lsm object
#'
#' @param n_samples Sample size
#' @param dim_latent Latent dimension
#' @param z_distribution List specifying the name and relevant information about
#' the distribution of the latent variable z
#' @param link String containing the name of the Link function
#' @param similarity String containing the name of the similarity function
#' @param n_initializations Number of initializations
#' @param max_iterations Number of iterations for beta and Z in each
#' initialization
#' @param tolerance tolerance for an early stop of the optimization algorithm
#' @param Z_norm_threshold Truncation threshold applied to Z.
#' @param max_step_norm Z step size in each iteration
#' @param model_return If 'best', returns only the model with highest
#' likelihood. If 'all', returns models from all initializations
#'
#' @return A list containing the metadata information
create_lsm_metadata = function(
  n_samples,
  dim_latent,
  z_distribution,
  link,
  similarity,
  n_initializations,
  max_iterations,
  tolerance,
  z_norm_threshold,
  max_step_norm,
  model_return
) {
  metadata = list(
    n_samples = n_samples,
    dim_latent = dim_latent,
    z_distribution = z_distribution,
    link = link,
    similarity = similarity,
    max_iterations = max_iterations,
    tolerance = tolerance,
    n_initializations = n_initializations,
    z_norm_threshold = z_norm_threshold,
    max_step_norm = max_step_norm,
    model_return = model_return
  )
  return(metadata)
}
