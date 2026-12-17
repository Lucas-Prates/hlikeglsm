#' Coefficients for glsm object
#'
#' @param glsm_object An object of the 'glsm' class
#' @return The regression coefficients
#' @export
coef.glsm = function(glsm_object, ...) {
  return(glsm_object$coefficients)
}


#' Coefficients for glsm object
#'
#' @param glsm_object An object of the 'glsm' class
#' @return The regression coefficients
#' @export
coefficients.glsm = function(glsm_object, ...) {
  return(glsm_object$coefficients)
}
