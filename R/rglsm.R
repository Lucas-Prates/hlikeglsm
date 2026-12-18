#' Generates a sample from the Latent Space Model
#'
#' @param n_nodes Number of nodes
#' @param coefficients Coefficients multiplying covariate array X. If 'intercept'
#' parameter is TRUE, then the first entry is used as a model intercept
#' @param intercept A flag indicating if to use the first entry in 'coefficient'
#' as an intercept
#' @param y_distribution Name of the distribution of Y
#' Available distributions for Y: c("bernoulli", "poisson", "normal").
#' @param similarity String containing the name of the similarity function.
#' Available similarity functions are: ("inner_product", "euclidean")
#' @param dim_similarity Latent dimension of z used in the similarity.
#' @param sigma_z Standard deviation for the latent variables not related to the
#' node random effects (nre).
#' @param sigma_nre Standard deviation for the latent variables related to the
#' node random effects (nre). Only used if an interaction containing "nre" is
#' selected and z is null.
#' @param z Latent variables Z used to generate Y. Default value is NULL, in
#' which case they are sampled as a dim_latent-dimensional spherical normal
#' distribution with (sigma_z^2 times Identity) variance for the non nre part
#' and normal with sigma_nre^2 variance for the nre (if selected).
#' @param X Covariates X used to generate Y. Default value is NULL, in which
#' case they are sampled from a normal(0, 1) distribution.
#' @param y_sd Standard deviation for Y|X,Z when Y has normal distribution, the
#' parameter is ignored for the distributions. Default value is 1.
#'
#' @return A glsm_data object that containing all information about the latent
#' space model.
#' @export
#'
#' @example
rglsm = function(
  n_nodes = 100L, # number of samples
  coefficients = c(0, 1),
  intercept = TRUE,
  random_effects = FALSE,
  y_distribution = "bernoulli",
  similarity = "inner_product",
  dim_similarity = 2,
  sigma_z = 1,
  sigma_nre = 1,
  z = NULL,
  X = NULL,
  y_sd = 1
) {

  # TODO: Implement validation
  # validate_rglsm(n_nodes, coefficients, dim_latent, interaction, x, z)

  if ((similarity == "")||(is.null(similarity))) {
    similarity = NULL
    dim_similarity = 0
  }
  latent_info = parse_latent_information(random_effects, similarity, dim_similarity)
  interaction = latent_info$interaction
  dim_latent = latent_info$dim_latent

  if (is.null(z)) {
     z = sample_from_z(n_nodes, dim_latent, interaction, sigma_z, sigma_nre)
     if (interaction == "nre") {
       z_parameters = list(sigma_nre = sigma_nre)
     }
     if ((interaction == "inner_product") || (interaction == "euclidean")) {
       z_parameters = list(sigma_z = sigma_z)

     } else{
       z_parameters = list(sigma_z = sigma_z, sigma_nre = sigma_nre)
     }
  }

  else {
    if (is.vector(z)) {
      z = as.matrix(z, ncol = 1)
    }
    z_parameters = NULL
    dim_latent = ncol(z)
  }

  dim_beta = length(coefficients)
  if (intercept) {dim_beta = dim_beta - 1}

  if ((is.null(X)) && (!is.null(coefficients))) {
    if (dim_beta > 0) {
      X = sample_from_x(n_nodes, dim_beta)
    }
  }


  # We generate the random variables outside of c++ in order for it to be fast
  # and to work correctly with set.seed :)
  # The aux variable is an auxiliary random variable whose values depend on the
  # distribution of Y and is used inside the c++ to correctly generate from
  # each distribution
  n_pairs = choose(n_nodes, 2)
  if (y_distribution == "bernoulli") {
    aux = runif(n_pairs);
  }
  # aux is not really used in this case :/
  # the algorithm runs on the slow rpois
  if (y_distribution == "poisson") {
    aux = 1;
  }
  if (y_distribution == "normal") {
    aux = rnorm(n_pairs, 0, y_sd)
  }

  augmented_X = augment_X(X, intercept, n_nodes)

  y = sample_glsm_y(
    n_nodes,
    interaction,
    y_distribution,
    augmented_X,
    z,
    coefficients,
    aux
  )

  if (!is.null(coefficients)) {
    if (intercept) {
      names(coefficients)[1] = "(Intercept)"
      if (dim_beta > 0) {
        names(coefficients)[2:(dim_beta + 1)] = paste0("X", 1:dim_beta)
      }
    } else {
      names(coefficients)[1:dim_beta] = paste0("X", 1:dim_beta)
    }
  }

  if (random_effects) {
    nre = z[, 1]
  } else {
    nre = NULL
  }
  if (dim_similarity > 0) {
    random_effects_indicator = 1 * random_effects
    z_similarity = z[, (1:dim_similarity) + random_effects_indicator]
  } else {
    z_similarity = NULL
  }

  glsm_data = list(
    y = y,
    X = X,
    z = z,
    nre = nre,
    z_similarity = z_similarity,
    metadata = list(
      n_nodes = n_nodes,
      intercept = intercept,
      coefficients = coefficients,
      y_distribution = y_distribution,
      interaction = interaction,
      z_parameters = z_parameters
    )
  )
  if (y_distribution == "normal") {
    glsm_data$metadata$y_sd = y_sd
  }
  class(glsm_data) = "glsm_data"

  return(glsm_data)
}

#' Auxiliary function to sample from z when it is not provided
sample_from_z = function(
  n_nodes,
  dim_latent,
  interaction,
  sigma_z,
  sigma_nre
) {
  if (interaction == "nre") {
    z = matrix(
      rnorm(n_nodes, 0, sigma_nre),
      nrow = n_nodes,
      ncol = 1
    )
  }
  if ((interaction == "inner_product") || (interaction == "euclidean")) {
    z = matrix(
      rnorm(n_nodes * dim_latent, 0, sigma_z),
      nrow = n_nodes,
      ncol = dim_latent
    )
  }
  if ((interaction == "nre_inner_product") || (interaction == "nre_euclidean")) {
    z = matrix(NA, nrow = n_nodes, ncol = dim_latent)
    z[, 2:dim_latent] = rnorm(n_nodes * (dim_latent - 1), 0, sigma_z)
    z[, 1] = rnorm(n_nodes, 0, sigma_nre)
  }
  return(z)
}

sample_from_x = function(
  n_nodes,
  dim_beta
) {
  X = array(rnorm(n_nodes * n_nodes * dim_beta, 0, 1),
        dim = c(n_nodes, n_nodes, dim_beta))
  for (k in 1:dim_beta) {
    X[, , k] = ((X[, , k] + t(X[, , k])) / (sqrt(2)))
    diag(X[, , k]) = 0
  }
  return(X)
}

############################## Validation Functions ############################
# TODO: implement validation
# validate_rglsm
