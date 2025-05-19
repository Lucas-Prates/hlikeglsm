#' Computes the log density of the latent variable z
#'
#' @param z Latent variable matrix
#' @param z_distribution List containing the information about the distribution
#' of z
#' @param gamma Parameter of the distribution of z
#'
#' @import mclust
#'
compute_logdensity_z = function(
  z,
  z_distribution,
  gamma
) {
  n_samples = nrow(z)
  if (z_distribution$name == "spherical_normal") {
    density_z = dnorm(z, 0, gamma$sd)
    logdensity = sum(log(density_z))
  }
  if (z_distribution$name == "gmm") {
    logdensity = 0
    p = gamma$parameters$pro
    if (is.null(z_distribution$n_groups)) {
     n_groups = gamma$G
    }
    else {
      n_groups = z_distribution$n_groups
    }
    for (i in 1:n_samples) {
      gaussian_density_vector = numeric(n_groups)
      for (group in 1:n_groups) {
        gaussian_density_vector[group] = mclust::dmvnorm(
          matrix(z[i, ], nrow = 1),
          mean = gamma$parameters$mean[, group],
          sigma = gamma$parameters$variance$sigma[, , group]
        )
      }
      density_z = p %*% gaussian_density_vector
      logdensity = logdensity + log(density_z)
    }
  }
  return(logdensity)
}
