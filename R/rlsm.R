#' Generates a sample from the Latent Space Model
#'
#' @param n_samples Number of vertices (1-dim integer)
#' @param intercept Intercept of the linear model (1-dimensional numeric)
#' @param beta Regression linear coefficients multiplying covariate array X.
#' The dimension must match the third dimension of array X.
#' @param link Name of the link function used to compute the probabilities.
#' Available link functions: c("logit", "probit", "cloglog").
#' @param similarity Name of the similarity function mapping pair of latent
#' variables to real numbers. Available similarity functions:
#' c("inner_product", "norm2").
#' @param sampler_x Sampler function for covariate matrix. Receives as input the
#' sample size. Must return a (n, n, p) array. Default considers independent
#' identically Gaussian distributed covariates X.
#' @param sampler_z Sampler function for latent variables. Receives as input the
#' sample size. Must return a (n, d) matrix, d being the latent space dimension.
#' Default considers a Spherical Gaussian Mixture Model with two communities.
#'
#' @return A lsm_data object that containing all information about the latent
#' space model.
#' @export
#'
#' @example
rlsm = function(
  n_samples = 100L, # number of samples
  intercept = 0,
  beta = 1,
  link = "logit",
  similarity = "inner_product",
  x_sampler = create_x_sampler_rnorm(dim_beta = length(beta)),
  z_sampler = create_z_sampler_spherical_normal()
) {

  # wrappers setup
  similarity_function = create_similarity_function(similarity)
  link_function = create_link_function(link)

  # Sample Z and X
  latent_info = z_sampler(n_samples)
  z = latent_info$z
  x_info = x_sampler(n_samples)
  x = x_info$x

  graph = igraph::make_empty_graph(n_samples, directed = FALSE)

  # sample graph
  for (i in 1:(n_samples - 1)) {
    for (j in (i + 1):n_samples) {
      z_similarity = similarity_function(z[i, ], z[j, ])
      prob = link_function(intercept + (x[i, j, ] %*% beta) + z_similarity)
      if (stats::runif(1) < prob) {
        graph = igraph::add_edges(graph, c(i, j))
      }
    }
  }

  lsm_data = list(
    graph = graph,
    x = x,
    z = z,
    metadata = list(
      n_samples = n_samples,
      intercept = intercept,
      beta = beta,
      link = link,
      similarity = similarity,
      x_parameters = x_info$parameters,
      z_parameters = latent_info$parameters
    )
  )
  class(lsm_data) = "lsm_data"

  return(lsm_data)
}

#' Creates a sampler for latent variables using a Spherical Gaussian
#'
#' @param dim_latent Dimension of latent space
#' @param sigma Standard deviation of the Spherical Gaussian
#'
#' @return A sampler function for z. The sampler returns a list with two keys,
#' "z" and "parameters". The "z" key contains a (n_samples, dim_latent) matrix
#' of the latent variables. The "parameters" key contains all metadata used
#' to sample the variables.
#' @export
#'
#' @examples
create_z_sampler_spherical_normal = function(
  dim_latent = 2L,
  sigma = 1
) {
  z_sampler = function(n_samples) {
    z = matrix(
      rnorm(n_samples * dim_latent, 0, sigma),
      nrow = n_samples,
      ncol = dim_latent
    )
    parameters = list(
      distribution_name = "spherical_normal",
      sigma = sigma
    )
    latent_info = list(
      z = z,
      parameters = parameters
    )
    return(latent_info)
  }
  return(z_sampler)
}

#' Creates a sampler for latent variables using a Spherical Gaussian
#' Mixture Model
#'
#' @param dim_latent Dimension of latent space
#' @param n_communities Number of communities/clusters
#' @param communities_prob Probabilities to sample from each community/cluster.
#' @param mu Matrix of dimension (n_communities, dim_latent) for Gaussian
#' Mixtures. Row mu[i, ] is the centroid of the i-th community.
#' @param sigma Numeric vector of length n_communities. Entry sigma[i] is the
#' standard deviation of the i-th community. The covariance matrix for the i-th
#' community is sigma[i] multiplied by the identity matrix.
#'
#' @return A sampler function for z. The sampler returns a list with two keys,
#' "z" and "parameters". The "z" key contains a (n_samples, dim_latent) matrix
#' of the latent variables. The "parameters" key contains all metadata used
#' to sample the variables.
#' @export
#'
#' @examples
create_z_sampler_gmm = function(
  dim_latent = 2L,
  n_communities = 2L,
  communities_prob = NULL,
  mu = NULL,
  sigma = NULL #
) {
  # setup parameters if needed
  if (is.null(communities_prob)) {
    communities_prob = stats::runif(n_communities)
    communities_prob = communities_prob / sum(communities_prob)
  }
  if (is.null(mu)) {
    mu = matrix(nrow = n_communities, ncol = dim_latent)
    for (i in 1:n_communities) {
      mu[i, ] = stats::rnorm(dim_latent, 0, sd = 1)
      # Re-scaling mu's in an attempt to diminish community overlap
      mu[i, ] = runif(1, 0.5, 2) * (mu[i, ] / norm(mu[i, ], "2"))
    }
  }
  if (is.null(sigma)) {
    sigma = stats::rexp(n_communities, rate = 2)
  }
  sampler_z = function(n_samples) {
    communities = sample(
      1:n_communities,
      n_samples,
      replace = TRUE,
      prob = communities_prob
    )
    z = matrix(nrow = n_samples, ncol = dim_latent)
    for (i in 1:n_samples) {
      com = communities[i]
      if (dim_latent > 1) {
        z[i, ] = stats::rnorm(n = dim_latent, mean = mu[com, ], sd = sigma[com])
      } else {
        z[i, ] = stats::rnorm(dim_latent, mu[com], sigma[com])
      }
    }
    parameters = list(
      distribution_name = "gmm",
      dim_latent = dim_latent,
      n_communities = n_communities,
      communities_prob = communities_prob,
      communities = communities,
      mu = mu,
      sigma = sigma
    )
    latent_info = list(
      z = z,
      parameters = parameters
    )
    return(latent_info)
  }
  return(sampler_z)
}

#' Creates a sampler for the covariates array x considering
#' a Gaussian distribution
#'
#' @param n_samples Number of samples
#' @param mu Mean of gaussian distribution
#' @param sigma Standard deviation of gaussian distribution
#'
#' @return  A sampler function for x. The sampler returns a list with two keys,
#' "x" and "parameters". The "x" key contains a
#' (n_samples, n_samples, dim_latent) array of the covariates. The "parameters"
#' key contains all metadata used to sample the variables.
#' @export
#'
#' @examples
create_x_sampler_rnorm = function(
  dim_beta,
  mu = 0,
  sigma = 1
) {
  sampler_x = function(n_samples) {
    x = array(rnorm(n_samples * n_samples * dim_beta, mu, sigma),
              dim = c(n_samples, n_samples, dim_beta))
    for (k in 1:dim_beta){
      x[, , k] = ((x[, , k] + t(x[, , k]) - mu) / (sqrt(2))) + mu
    }
    x_info = list(
      x = x,
      parameters = list(mu = mu, sigma = sigma)
    )
    return(x_info)
  }
  return(sampler_x)
}
