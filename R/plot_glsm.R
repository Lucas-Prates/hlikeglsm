#' Plots Latent Space Model data
#'
#' @param glsm A glsm data object to be plotted
#' @param color_vector Color vector for the communities
#'
#' @export
#'
#' @examples
plot.lsm_data = function(
  lsm,
  color_vector = c(
    "red",
    "blue",
    "green",
    "purple",
    sample(grDevices::colors())
  )
) {
  dim_latent = ncol(lsm$z)
  if (lsm$metadata$z_parameters$distribution_name == "spherical_normal") {
    # plots latent variables if d is 2 or 3
    vertex_colors = "red"
    if (dim_latent %in% c(2, 3)) {
      user_mfrow = par()$mfrow
      par(mfrow = c(1, 2))
      if (dim_latent == 2) {
        plot(
          lsm$z,
          xlab = "Z1",
          ylab = "Z2",
          main = "Latent Space"
        )
      } else {
        cat("Plot of the latent variables is only available when d=2.")
      }
    }
  }

  if (lsm$metadata$z_parameters$distribution_name == "gmm") {
    vertex_colors = color_vector[lsm$metadata$z_parameters$communities]
    # plots latent variables if d is 2 or 3
    if (dim_latent %in% c(2, 3)) {
      user_mfrow = par()$mfrow
      par(mfrow = c(1, 2))
      if (dim_latent == 2) {
        plot(
          lsm$z, col = vertex_colors,
          xlab = "Z1",
          ylab = "Z2",
          main = "Latent Space"
        )
      } else {
        cat("Plot of the latent variables is only available when d=2.")
      }
    }
  }

  graphics::plot(
    lsm$graph,
    vertex.color = vertex_colors,
    vertex.size = 5,
    vertex.label = "",
    layout = lsm$z,
    main = "Observed Graph"
  )

  # restores user settings
  if (dim_latent %in% c(2, 3)) {
    graphics::par(mfrow = user_mfrow)
  }
  return(invisible(lsm))
}
