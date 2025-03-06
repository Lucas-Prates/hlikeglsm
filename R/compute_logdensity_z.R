#' Computes the log density of the latent variable z
#'
#' @param z Latent variable matrix
#' @param z_distribution List containing the information about the distribution
#' of z
#' @param gamma Parameter of the distribution of z
compute_logdensity_z = function(
  z,
  z_distribution,
  gamma
) {
  if (z_distribution$name == "spherical_normal") {
    density_z = dnorm(z, 0, gamma$sd)
    logdensity = sum(log(density_z))
  }
  return(logdensity)
}
