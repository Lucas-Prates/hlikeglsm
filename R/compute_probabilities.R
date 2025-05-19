#' Computes edge probabilities in the Latent Space Model
#'
#' @param lsm_obj Computes the edges probabilities from a fitted LSM
#' @param x The covariate array matrix used to fit the model
#'
#' @return A n_samples x n_samples matrix whose entry (i,j) contains the
#' probability of existing an edge between the i-th and j-th nodes.
#'
#' @export
compute_probabilities = function(
  lsm_obj,
  x
) {
  link_function = create_link_function(lsm_obj$metadata$link)
  similarity_function = create_similarity_function(lsm_obj$metadata$similarity)
  eta_probabilities_info = compute_eta_probabilities(
    lsm_obj$metadata$n_samples,
    x,
    lsm_obj$z,
    lsm_obj$beta,
    link_function,
    similarity_function
  )
  probabilities = eta_probabilities_info$probabilities

  return(probabilities)
}

compute_eta_probabilities = function(
  n_samples,
  x,
  z,
  beta,
  link_function,
  similarity_function
) {

  eta = matrix(-Inf, n_samples, n_samples)
  for (i in 1:n_samples) {
    for (j in 1:n_samples) {
      if (i < j) {
        eta[i, j] = x[i, j, ] %*% beta + similarity_function(z[i, ], z[j, ])
      }
      if (j < i) {
        eta[i, j] = eta[j, i]
      }
    }
  }
  probabilities = link_function(eta)
  output_list = list(
    eta = eta,
    probabilities = probabilities
  )
  return(output_list)
}
