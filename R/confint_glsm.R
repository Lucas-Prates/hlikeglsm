#' Confidence intervals for the regression coefficients of a glsm object
#'
#' @param glsm_object An object of the 'glsm' class
#' @param level An object of the 'glsm' class
#' @return A confidence interval matrix whose columns are the lower and upper
#' percentiles values for each of the coefficients (rows)
#' @export
confint.glsm = function(glsm_object, level = 0.95, ...) {
  dim_coefficients = length(glsm_object$coefficients)
  if (dim_coefficients == 0) {
    return(NULL)
  }
  confint_matrix = matrix(NA, nrow = dim_coefficients, ncol = 2)
  percentile = (1 + level) / 2
  lower_percentile_text = paste0(1 - percentile, "%")
  upper_percentile_text = paste0(1 - percentile, "%")
  colnames(confint_matrix) = c(lower_percentile_text, upper_percentile_text)
  rownames(confint_matrix) = names(glsm_object$coefficients)
  for (i in 1:dim_coefficients) {
    coef_value = glsm_object$coefficients[i]
    coef_sd = sqrt(glsm_object$vcov[i, i])
    confint_matrix[i, ] = compute_confint(coef_value, coef_sd, level)
  }

  return(confint_matrix)
}
