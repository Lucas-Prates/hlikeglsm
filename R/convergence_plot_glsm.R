#' Shows a convergence plot for a fitted Generalized Latent Space Model
#'
#' @param glsm_obj A GLSM object containing the fitted model information
#' @param parameter The parameter which the user wants to display the
#' convergence plot. The available options are: "intercept", "beta", "gamma"
#' and "z".
#' @param true_value The true value of the parameter, if known. The value is
#' marked as a dashed red line in the convergence plots.
#'
#' @export
#'
#' @examples
convergence_plot = function(glsm_obj, parameter, true_value = NULL) {
  ylim = NULL
  if (parameter == "beta") {
    dim_beta = length(glsm_obj$beta)

    if (!is.null(true_value)) {
      if (length(true_value) != dim_beta) {
        stop("The dimension of the 'true_value' input does not match
             the dimension of beta")
      }
    }

    mfrow_dim = ceiling(sqrt(dim_beta))
    user_par = par(mfrow = c(mfrow_dim, mfrow_dim))
    for (i in 1:dim_beta) {
      if (!is.null(true_value)) {
        ylim = c(
          min(glsm_obj$convergence_beta[, i], true_value[i]),
          max(glsm_obj$convergence_beta[, i], true_value[i])
        )
      }
      plot(
        glsm_obj$convergence_beta[, i],
        xlab = "Iteration number",
        ylab = paste0("Beta ", i),
        main = paste0("Convergence plot for Beta ", i),
        ylim = ylim
      )
      if (!is.null(true_value)) {
        abline(h = true_value[i], col = "red", lty = "dashed")
      }
    }
    on.exit(par(user_par))
  } else if (parameter == "intercept") {
    ylim = c(
      min(glsm_obj$convergence_intercept, true_value),
      max(glsm_obj$convergence_intercept, true_value)
    )
    plot(
      glsm_obj$convergence_intercept,
      xlab = "Iteration number",
      ylab = "Intercept",
      main = "Convergence plot for the intercept",
      ylim = ylim
    )
    if (!is.null(true_value)) {
      abline(h = true_value, col = "red", lty = "dashed")
    }
  } else if (parameter == "gamma") {
    # TODO: include a selection statement for the type of distribution of z
    ylim = c(
      min(glsm_obj$convergence_gamma, true_value),
      max(glsm_obj$convergence_gamma, true_value)
    )
    plot(
      glsm_obj$convergence_gamma,
      xlab = "Iteration number",
      ylab = "Sigma",
      main = "Convergence plot for the sigma",
      ylim = ylim
    )
    if (!is.null(true_value)) {
      abline(h = true_value, col = "red", lty = "dashed")
    }
  } else if (parameter == "z") {
    plot(
      glsm_obj$convergence_z_norm_diff,
      xlab = "Iteration number",
      ylab = "Norm differences z",
      main = "Convergence plot for z",
      ylim = c(0, max(glsm_obj$convergence_z_norm_diff))
    )
    abline(h = 0, col = "red", lty = "dashed")
  } else {
    stop_message = paste0(
      "The convergence plot is not available for the parameter. Valid options ",
      "are: 'beta', 'intercept', 'gamma' and 'z' "
    )
    stop(stop_message)
  }
  warning_message = paste0(
    "The convergence plot is used to check the convergence of the numerical ",
    "algorithm, not the statistical convergence."
  )
  warning(warning_message)
  return(invisible())
}
