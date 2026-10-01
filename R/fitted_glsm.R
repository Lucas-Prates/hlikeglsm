#' Returns fitted values for a GLSM
#' @param glsm_obj A GLSM object
#' @param x The covariates array used to fit the values
#' @export
fitted.glsm = function(glsm_obj, x) {
  fitted_values = fitted_glsm(
    x,
    glsm_obj$z,
    glsm_obj$metadata$y_distribution,
    glsm_obj$metadata$interaction,
    glsm_obj$metadata$n_samples,
    glsm_obj$beta,
    glsm_obj$intercept
  )
  return(fitted_values)
}
