#' Variance and covariance matrix for the coefficients of a glsm object
#'
#' @param glsm_object An object of the 'glsm' class
#' @return Variance and covariance matrix for the coefficients
#' @export
vcov.glsm = function(glsm_object, ...) {
  return(glsm_object$vcov)
}
