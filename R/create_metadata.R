create_metadata = function (
  n_samples,
  dim_latent,
  z_distribution,
  link,
  similarity,
  n_iterations,
  n_initializations,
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
    n_iterations = n_iterations,
    n_initializations = n_initializations,
    z_norm_threshold = z_norm_threshold,
    max_step_norm = max_step_norm,
    model_return = model_return
  )
  return(metadata)
}
