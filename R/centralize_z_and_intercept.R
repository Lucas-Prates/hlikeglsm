#' Centralizes Z to have zero mean and corrects the intercept to compensate
centralize_z_and_intercept = function(z, intercept, interaction) {
  n_nodes = nrow(z)
  dim_latent = ncol(z)
  if ((interaction == "nre_inner_product") || (interaction == "nre_euclidean")) {
    mean_nre = mean(z[, 1])
    mean_z = apply(z[, 2:dim_latent], 2, mean)
    new_z = z
    new_z[, 1] = z[, 1] - mean_nre
    new_z[, 2:dim_latent] = z[, 2:dim_latent] - rep(mean_z, each = n_nodes)
    if (interaction == "nre_inner_product") {
      new_intercept = intercept + (2 * mean_nre) + (mean_z %*% mean_z)
    }
    if (interaction == "nre_euclidean") {
      new_intercept = intercept + (2 * mean_nre)
    }
  } else if (interaction == "nre") {
    mean_nre = mean(z)
    new_z = z - mean_nre
    new_intercept = intercept + (2 * mean_nre)
  } else {
    mean_z = apply(z, 2, mean)
    new_z = z - rep(mean_z, n_nodes)
    if (interaction == "inner_product") {
      new_intercept = intercept + (mean_z %*% mean_z)
    } else {
      new_intercept = intercept
    }
  }
  transformed_values = list(z = new_z, intercept = new_intercept)
  return(transformed_values)
}
