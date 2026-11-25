#' @export
delete_me_augment = function(X, intercept, n_nodes) {
  return(augment_X(X, intercept, n_nodes))
}
#' @export
delete_me_vectorize = function(y, X, intercept) {
  n_nodes = dim(y)[1]
  aug_X = augment_X(X, intercept, n_nodes)
  vectorized_data = vectorize_xy(n_nodes, aug_X, y)
  return(vectorized_data)
}
