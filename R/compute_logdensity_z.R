#' Computes the log density of the latent variable z
#'
#' @param interaction String containing the name of the interaction function
#' @param z Latent variable matrix
#' @param gamma Parameter of the distribution of z
#'
compute_logdensity_z = function(
  interaction,
  z,
  gamma
) {
  n_samples = nrow(z)
  dim_latent = ncol(z)
  if ((interaction == "nre_inner_product") || (interaction == "nre_euclidean")) {
    density_z = dnorm(z[, 1], 0, gamma$nre_sd)
    density_z = density_z * dnorm(z[, 2:dim_latent], 0, gamma$sd)
  } else if (interaction == "nre") {
    density_z = dnorm(z, 0, gamma$nre_sd)
  } else {
    density_z = dnorm(z, 0, gamma$sd)
  }
  logdensity = sum(log(density_z))
  return(logdensity)
}
