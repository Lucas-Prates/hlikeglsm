#' Computes the solution to the orthogonal Procrustes problem
#'
#' @param a First input Matrix
#' @param b Second input matrix
#'
#' @return The minimum distance between A and B up to an orthogonal
#' transformation
#' @export
solve_orthogonal_procrustes = function(a, b) {
  svd_m = svd(t(b) %*% a)
  r = svd_m$u %*% t(svd_m$v)
  return(norm((r %*% t(a)) - t(b), "F"))
}

#' Computes the best alignment of two matrices by an orthogonal transformation
#'
#' @param a First input Matrix
#' @param b Second input matrix
#'
#' @return The best alignment of the two input matrices when an orthogonal
#' transformation is applied to the first one
#' @export
orthogonal_procrustes_matrices = function(a, b) {
  svd_m = svd(t(b) %*% a)
  r = svd_m$u %*% t(svd_m$v)
  matrices_list = list(a = a %*% t(r), b = b)
  return(matrices_list)
}

#' Computes the maximum difference between vectors after the Procrustes
#' transformation
#'
#' @param a First input Matrix
#' @param b Second input matrix
#'
#' @return The maximum distance between A and B after the Procrustes
#' transformation was applied
#' @export
compute_procrustes_maximum = function(a, b) {
  svd_m = svd(t(b) %*% a)
  r = svd_m$u %*% t(svd_m$v)
  maximum_diff = 0
  for (i in 1:seq_len(row(a))) {
    maximum_diff = max(maximum_diff, norm((r %*% a[i, ]) - b[i, ], "2"))
  }
  return(maximum_diff)
}
