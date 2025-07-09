hlike_z_node_fun = function(
  z_node,
  x_offset,
  y_node,
  z_without_node,
  z_distribution,
  gamma,
  link_function,
  similarity,
  scale = 1
) {

  ### conditional loglike part
  if (similarity == "euclidean_norm") {
    # optimize the computation for the euclidean norm
    alpha_z = - (apply(
      t(z_without_node) - z_node,
      MARGIN = 2,
      FUN = norm,
      type = "2"
      ) ^ 2
    )
  }
  p = sapply(link_function(x_offset + alpha_z), truncate_prob)
  hlike = sum(log(1 - p) + (y_node * log(p / (1 - p))))
  ###

  ### logdensity z
  logdensity_z = 0
  #if (z_distribution$name == "spherical_normal") {
  #    logdensity_z = - (1 / (2 * (gamma$sd ^ 2))) * (norm(z_node, "2") ^ 2)
  #}
  ###
  #n_samples = length(y_node) + 1
  #regularization = - (1 / n_samples) * (1 / (norm(z_node, "2") ** 2))

  #hlike = hlike + logdensity_z + regularization
  hlike = hlike + logdensity_z

  return(scale * hlike)
}

hlike_z_node_grad = function(
  z_node,
  x_offset,
  y_node,
  z_without_node,
  z_distribution,
  gamma,
  link_function,
  similarity,
  scale = 1
) {

  ### conditional loglike part
  if (similarity == "euclidean_norm") {
    # optimize the computation for the euclidean norm
    alpha_z = - (apply(t(z_without_node) - z_node, 2, norm, type = "2") ^ 2)
    z_diff = 2 * t(t(z_without_node) - z_node)
  }
  p = sapply(link_function(x_offset + alpha_z), truncate_prob)
  grad = apply((y_node - p) * z_diff, 2, sum)
  ###

  ### logdensity z
  dim_latent = length(z_node)
  logdensity_z_grad = rep(0, dim_latent)
  if (z_distribution$name == "spherical_normal") {
      logdensity_z_grad = - (1 / (gamma$sd ^ 2)) * z_node
  }
  ###

  ### regularization
  #n_samples = length(y_node) + 1
  #regularization_grad  = - (1 / n_samples) * 2 * z_node / (norm(z_node, "2") ** 4)
  ###
  #grad = grad + logdensity_z_grad + regularization_grad

  grad = grad + logdensity_z_grad
  return(scale * grad)
}

h_like_inequality = function(
  z_node,
  x_offset,
  y_node,
  z_without_node,
  z_distribution,
  gamma,
  link_function,
  similarity,
  scale = 1
) {
  minimum_norm = 0
  return(-(norm(z, "2") - minimum_norm))
}

h_like_inequality_grad = function(
  z_node,
  x_offset,
  y_node,
  z_without_node,
  z_distribution,
  gamma,
  link_function,
  similarity,
  scale = 1
) {
  return(-2 * z)
}
