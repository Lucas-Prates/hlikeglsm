#' Computes the solution to the orthogonal Procrustes problem
#'
#' @param A First input Matrix
#' @param B Second input matrix
#'
#' @return The minimum distance between A and B up to an orthogonal
#' transformation
#' @export
solve_orthogonal_procrustes = function(A, B){
  svd_M = svd(t(B) %*% A)
  R = svd_M$u %*% t(svd_M$v)
  return(norm((R %*% t(A)) - t(B), "F"))
}

#' Computes the best alignment of two matrices by an orthogonal transformation
#'
#' @param A First input Matrix
#' @param B Second input matrix
#'
#' @return The best alignment of the two input matrices when an orthogonal
#' transformation is applied to the first one
#' @export
orthogonal_procrustes_matrices = function(A, B){
  svd_M = svd(t(B) %*% A)
  R = svd_M$u %*% t(svd_M$v)
  list(A = A %*% t(R), B = B)
}

#' Computes the maximum difference between vectors after the Procrustes
#' transformation
#'
#' @param A First input Matrix
#' @param B Second input matrix
#'
#' @return The maximum distance between A and B after the Procrustes
#' transformation was applied
#' @export
compute_procrustes_maximum = function(A, B){
  svd_M = svd(t(B) %*% A)
  R = svd_M$u %*% t(svd_M$v)
  maximum_diff = 0
  for(i in 1:nrow(A)){
    maximum_diff = max(maximum_diff, norm((R %*% A[i, ]) - B[i, ], "2"))
  }
  return(maximum_diff)
}
