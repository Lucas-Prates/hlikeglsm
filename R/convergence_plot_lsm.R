#' Shows a convergence plot for a fitted Latent Space Model
#'
#' @param lsm_obj A LSM object containing the fitted model information
#' @param parameter The parameter which the user wants to display the convergence
#' plot. The available options are: "intercept", "beta", "gamma" and "z".
#'
#' @return
#' @export
#'
#' @examples
convergence_plot = function(lsm_obj, parameter) {
  if (parameter == "beta") {
    user_mfrow = par()$mfrow
    dim_beta = length(lsm_obj$beta)
    mfrow_dim = ceiling(sqrt(dim_beta))
    par(mfrow = c(mfrow_dim, mfrow_dim))
    for(i in 1:dim_beta){
      plot(
        lsm_obj$convergence_beta[, i],
        xlab = "Iteration number",
        ylab = paste0("Beta ", i),
        main = paste0("Convergence plot for Beta ", i)
        )
    }
    par(mfrow = user_mfrow)
  }  else if (parameter == "intercept") {
    plot(
      lsm_obj$convergence_intercept,
      xlab = "Iteration number",
      ylab = "Intercept",
      main = "Convergence plot for the intercept"
    )
  } else if (parameter == "gamma") {
    # TODO: include a selection statement for the type of distribution of z
    plot(
      lsm_obj$convergence_gamma,
      xlab = "Iteration number",
      ylab = "Sigma",
      main = "Convergence plot for the sigma"
    )
  } else if (parameter == "z") {
    plot(lsm_result$z)
    plot(
      lsm_obj$convergence_z_norm_diff,
      xlab = "Iteration number",
      ylab = "Norm differences z",
      main = "Convergence plot for z"
    )
  } else {
    stop("The convergence plot is not avaiable for the parameter.
         Valid options are: 'beta', 'intercept', 'gamma' and 'z' ")
  }
}
