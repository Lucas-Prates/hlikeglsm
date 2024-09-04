#' Generates a sample from the Latent Space Model
#'
#' @param n_samples Number of vertices (1-dim integer)
#' @param intercept Intercept of the linear model (1-dimensional numeric)
#' @param beta Regression linear coefficients multiplying covariate array X.
#' The dimension must match the third dimension of array X.
#' @param link Name of the link function used to compute the probabilities.
#' Available link functions: c("logit", "probit").
#' @param similarity Name of the similarity function mapping pair of latent variables
#' to real numbers. Available similarity functions: c("dotproduct", "norm2").
#' @param sampler_X Sampler function for covariate matrix. Receives as input the
#' sample size. Must return a (n, n, p) array. Default considers independent
#' identically Gaussian distributed covariates X.
#' @param sampler_Z Sampler function for latent variables. Receives as input the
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
  similarity = "dotproduct",
  X_sampler = create_X_sampler_rnorm(dim_beta = length(beta)),
  Z_sampler = create_Z_sampler_gmm()
){

  # wrappers setup
  similarity_function = create_similarity_function(similarity)
  link_function = create_link_function(link)
  dim_beta = length(beta)

  # Sample Z and X
  latent_info = Z_sampler(n_samples)
  Z = latent_info$Z
  X_info = X_sampler(n_samples)
  X = X_info$X

  graph = igraph::make_empty_graph(n_samples, directed = FALSE)

  # sample graph
  for(i in 1:(n_samples - 1)){
    for(j in (i + 1):n_samples){
      Z_similarity = similarity_function(Z[i, ], Z[j, ])
      prob = link_function(intercept + (X[i, j, ] %*% beta) + Z_similarity)
      if(stats::runif(1) < prob){
        graph = igraph::add_edges(graph, c(i, j))
      }
    }
  }

  lsm_data = list(
    graph = graph,
    X = X,
    Z = Z,
    metadata = list(
      n_samples = n_samples,
      intercept = intercept,
      beta = beta,
      link = link,
      similarity = similarity,
      X_parameters = X_info$parameters,
      Z_parameters = latent_info$parameters
    )
  )
  class(lsm_data) = "lsm_data"

  return(lsm_data)
}

#' Creates a sampler for latent variables using a Spherical Gaussian Mixture Model
#'
#' @param dim_latent Dimension of latent space
#' @param n_communities Number of communities/clusters
#' @param communities_prob Probabilities to sample from each community/cluster.
#' @param mu Matrix of dimension (n_communities, dim_latent) for Gaussian Mixtures.
#' Row mu[i, ] is the centroid of the i-th community.
#' @param sigma Numeric vector of length n_communities. Entry sigma[i] is the
#' standard deviation of the i-th community. The covariance matrix for the i-th
#' community is sigma[i] multiplied by the identity matrix.
#'
#' @return A sampler function for Z. The sampler returns a list with two keys,
#' "Z" and "parameters". The "Z" key contains a (n_samples, dim_latent) matrix
#' of the latent variables. The "parameters" key contains all metadata used
#' to sample the variables.
#' @export
#'
#' @examples
create_Z_sampler_gmm = function(
  dim_latent = 2L,
  n_communities = 2L,
  communities_prob = NULL,
  mu = NULL,
  sigma = NULL #
){
  # setup parameters if needed
  if(is.null(communities_prob)){
    communities_prob = stats::runif(n_communities)
    communities_prob = communities_prob / sum(communities_prob)
  }
  if(is.null(mu)){
    mu = matrix(nrow = n_communities, ncol = dim_latent)
    for(i in 1:n_communities){
      mu[i, ] = stats::rnorm(dim_latent, 0, sd = 1)
      # Re-scaling mu's in an attempt to diminish community overlap
      mu[i, ] = runif(1, 0.5, 2) * (mu[i, ] / norm(mu[i, ], "2"))
    }
  }
  if(is.null(sigma)){
    sigma = stats::rexp(n_communities, rate = 2)
  }
  sampler_Z = function(n_samples){
    communities = sample(1:n_communities, n_samples, replace = TRUE, prob = communities_prob)
    Z = matrix(nrow = n_samples, ncol = dim_latent)
    for(i in 1:n_samples){
      com = communities[i]
      if(dim_latent > 1){
        Z[i, ] = stats::rnorm(n = dim_latent, mean = mu[com, ], sd = sigma[com])
      }
      else{
        Z[i, ] = stats::rnorm(dim_latent, mu[com], sigma[com])
      }
    }
    parameters = list(
      dim_latent = dim_latent,
      n_communities = n_communities,
      communities_prob = communities_prob,
      communities = communities,
      mu = mu,
      sigma = sigma
    )
    latent_info = list(
      Z = Z,
      parameters = parameters
    )
    return(latent_info)
  }
  return(sampler_Z)
}

#' Creates a sampler for the covariates array X considering
#' a Gaussian distribution
#'
#' @param n_samples Number of samples
#' @param mu Mean of gaussian distribution
#' @param sigma Standard deviation of gaussian distribution
#'
#' @return  A sampler function for X. The sampler returns a list with two keys,
#' "X" and "parameters". The "X" key contains a (n_samples, n_samples, dim_latent)
#' array of the covariates. The "parameters" key contains all metadata used
#' to sample the variables.
#' @export
#'
#' @examples
create_X_sampler_rnorm = function(
    dim_beta,
    mu = 0,
    sigma = 1
){
  sampler_X = function(n_samples){
    X = array(rnorm(n_samples * n_samples * dim_beta, mu, sigma),
              dim = c(n_samples, n_samples, dim_beta))
    X_info = list(
      X = X,
      parameters = list(mu = mu, sigma = sigma)
    )
    return(X_info)
  }
  return(sampler_X)
}
