#' Initialize LSM parameters
#'
#' @param initial_z An n x d matrix containing initial values of the latent
#' variable z. The default is NULL, which then uses random initialization
#' for the models
#' @param regression_data List containing the x and y regression matrix/vector
#' @param n_samples Number of nodes
#' @param dim_latent Dimension of the latent space
#' @param z_distribution List containing the information about the distribution
#' of z
#' @param link Link function
#' @param similarity_function Similarity function
#'
#' @return Returns a list with initialized values of z, gamma, beta and the
#' intercept
initialize_lsm = function(
  initial_z,
  regression_data,
  n_samples,
  dim_latent,
  z_distribution,
  link,
  similarity_function
) {
  if (z_distribution$name == "spherical_normal") {
    # TODO: allow gamma parameters to be taken as input
    if (is.null(initial_z)) {
      gamma = list()
      gamma$sd = rgamma(1, 1)
      z = matrix(
        rnorm(
          n_samples * dim_latent,
          0,
          gamma$sd
        ),
        nrow = n_samples
      )
    } else {
      z = initial_z
      gamma = list()
      gamma$sd = sd(z)
    }
  }
  if (z_distribution$name == "gmm") {
    # TODO: allow gamma parameters to be taken as input
    if (is.null(initial_z)) {
      z_sampler = create_z_sampler_gmm(
        dim_latent = z_distribution$dim_latent,
        n_communities = z_distribution$n_groups
      )
      z_info = z_sampler(n_samples = n_samples)
      z = z_info$z
      gamma = mclust::Mclust(z, G = z_distribution$n_groups, verbose = FALSE)
    } else {
      z = initial_z
      gamma = mclust::Mclust(z, G = z_distribution$n_groups, verbose = FALSE)
    }
  }
  z_regression_vector = build_z_regression_vector(
    n_samples,
    similarity_function,
    z
  )
  update_beta_info = update_beta_lsm(
    x = regression_data$x_regression_matrix,
    y = regression_data$y_regression_vector,
    z_regression_vector = z_regression_vector,
    initial_beta = NULL,
    initial_intercept = NULL,
    link = link
  )
  intercept = update_beta_info$intercept
  beta = update_beta_info$beta
  logdensity_z = compute_logdensity_z(
    z,
    z_distribution,
    gamma
  )
  loglike = update_beta_info$loglike
  hlikelihood = loglike + logdensity_z
  initialization_data = list(
    z = z,
    gamma = gamma,
    intercept = intercept,
    beta = beta,
    hlikelihood = hlikelihood
  )
  return(initialization_data)
}
