#' Initialize LSM parameters
#'
#' @param z_initialization An n x d matrix containing initial values of the latent
#' variable z. The default is NULL, which then uses random initialization
#' for the models
#' @param y Adjacency matrix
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
  z_initialization,
  y,
  regression_data,
  n_samples,
  dim_latent,
  z_distribution,
  link,
  similarity_function
) {
  if (is.character(z_initialization)) {
    if (z_initialization == "spectral") {
      graph_laplacian = diag(apply(y, 1, sum)) - y
      graph_eigen = eigen(graph_laplacian)
      graph_eigen$values = rev(graph_eigen$values)
      graph_eigen$vectors = graph_eigen$vectors[, n_samples:1]
      zero_thr = 1e-10
      # counts the number of components by computing how many eigenvalues are 0
      n_components = sum(graph_eigen$values < zero_thr)
      z = graph_eigen$vectors[, (n_components + 1):(n_components + 2)]

      if (z_distribution$name == "spherical_normal") {
        gamma = list()
        gamma$sd = sd(z)
      }
      if (z_distribution$name == "gmm") {
        gamma = mclust::Mclust(z, G = z_distribution$n_groups, verbose = FALSE)
      }
    } else if (z_initialization == "random") {
      if (z_distribution$name == "spherical_normal") {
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
      }
      if (z_distribution$name == "gmm") {
        if (is.null(z_distribution$n_groups)) {
          n_groups = 2
        } else {
          n_groups = z_distribution$n_groups
        }
        z_sampler = create_z_sampler_gmm(
          dim_latent = z_distribution$dim_latent,
          n_communities = n_groups
        )
        z_info = z_sampler(n_samples = n_samples)
        z = z_info$z
        gamma = mclust::Mclust(z, G = z_distribution$n_groups, verbose = FALSE)
      }
    } else {
      stop("Valid z initialization strings are 'random' and 'spectral'")
    }
  } else {
    if (z_distribution$name == "spherical_normal") {
      # TODO: allow gamma parameters to be taken as input
        z = z_initialization
        gamma = list()
        gamma$sd = sd(z)
      }
    if (z_distribution$name == "gmm") {
        z = z_initialization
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
