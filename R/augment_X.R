#' Introduces an additional dimension if there is an intercept
#' @param X Covariates matrix. Can be NULL.
#' @param intercept A Boolean representing if intercept is to be fitted
#' @param n_nodes Number of nodes
augment_X = function(X, intercept, n_nodes) {
  dim_coefficients = dim(X)[3]
  if (is.null(dim_coefficients)) {dim_coefficients = 0}
  if (intercept) {
    dim_coefficients = dim_coefficients + 1
  }

  if (dim_coefficients == 0) {
    augmented_X = NULL
  } else {
    if (intercept) {
      augmented_X = array(NA, dim = c(n_nodes, n_nodes, dim_coefficients))
      augmented_X[, , 1] = 1
      if (dim_coefficients > 1) {
        augmented_X[, , 2:(dim_coefficients)] = X
      }
    } else {
      augmented_X = X
    }
  }
  return(augmented_X)
}
