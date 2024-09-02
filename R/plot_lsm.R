#' Plots Latent Space Model data
#'
#' @param lsm A lsm data object to be plotted
#' @param color_vector Color vector for the communities
#'
#' @return
#' @export
#'
#' @examples
plot.lsm_data = function(
    lsm,
    color_vector = c("red", "blue", "green", "purple",
                     sample(grDevices::colors())
                    )
){

  vertex_colors = color_vector[lsm$communities]
  # plots latent variables if d is 2 or 3
  if(lsm$dim_latent %in% c(2, 3)){
    user_mfrow = par()$mfrow
    par(mfrow = c(1, 2))
    if(lsm$dim_latent == 2){
      plot(
        lsm$Z, col = vertex_colors,
        xlab = "Z1",
        ylab = "Z2",
        main = "Latent Space"
      )
    }
  }

  graphics::plot(
    lsm$graph,
    vertex.color = vertex_colors,
    vertex.size = 5,
    layout = lsm$Z,
    main = "Observed Graph"
  )

  # restores user settings
  if(lsm$dim_latent %in% c(2, 3)){
    graphics::par(mfrow = user_mfrow)
  }

}
