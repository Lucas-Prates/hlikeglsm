compute_eta_predictions = function(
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
  predictions = link_function(eta)
  output_list = list(
    eta = eta,
    predictions = predictions
  )
  return(output_list)
}
