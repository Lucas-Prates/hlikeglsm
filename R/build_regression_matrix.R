#' Transforms X and Y to regression data format
#'
#' @param n_samples Number of nodes
#' @param x Covariate array (n, n, p)
#' @param y Adjacency matrix
#'
#' @return A list containing three elements:
#' y_regression_vector: a (n * (n-1) / 2) dimensional vector of the binary
#' target
#' x_regression_matrix: a (n * (n-1) / 2, p + 1) matrix of covariates
#' node_indices_matrix: a matrix whose i-th row contains all observations
#' indices in regression form that correspond to the i-th node. Note that
#' entry (i, j) does *NOT* correspond to the observation index associated
#' between node i and node j.
#' @export
build_regression_data = function(n_samples, x, y, intercept_function) {
  dim_x = dim(x)[3]
  x_regression_matrix = matrix(NA, nrow = choose(n_samples, 2), ncol = dim_x + 1)
  y_regression_vector = matrix(NA, nrow = choose(n_samples, 2), ncol = 1)

  # we need to know which indices of the regression matrices are associated to
  # which samples. Each row of this matrix provides the indices that
  # are associate with the node with index given by the row
  node_indices_matrix = matrix(NA, nrow = n_samples, ncol = n_samples - 1)

  # used to make it easy to insert elements in node_indices_matrix
  node_insertion_col = numeric(n_samples)

  row_number = 0
  for (i in 1:(n_samples - 1)) {
    for (j in (i + 1):(n_samples)) {
      row_number = row_number + 1
      y_regression_vector[row_number] = y[i, j]
      x_regression_matrix[row_number, 1] = intercept_function(n_samples)
      x_regression_matrix[row_number, 2:(dim_x + 1)] = x[i, j, ]
      node_insertion_col[i] = node_insertion_col[i] + 1
      node_indices_matrix[i, node_insertion_col[i]] = row_number
      node_insertion_col[j] = node_insertion_col[j] + 1
      node_indices_matrix[j, node_insertion_col[j]] = row_number
    }
  }
  xy_info = list(
    x_regression_matrix = x_regression_matrix,
    y_regression_vector = y_regression_vector,
    node_indices_matrix = node_indices_matrix
  )
  return(xy_info)
}

#' Transforms Z into regression data format
#'
#' @param n_samples Number of samples
#' @param z Latent variables matrix (n, d)
#'
#' @return A vector (n * (n-1) / 2) containing the value of the similarities
#' between z. The row number associated with similarity(z_i, z_j) can be
#' obtained from 'node_indices_matrix' computed in 'build_regression_data'.
#' @export
build_z_regression_vector = function(n_samples, similarity_function, z) {
  z_regression_vector = numeric(choose(n_samples, 2))
  row_number = 0
  for (i in 1:(n_samples - 1)) {
    for (j in (i + 1):(n_samples)) {
      row_number = row_number + 1
      z_regression_vector[row_number] = similarity_function(z[i, ], z[j, ])
    }
  }
  return(z_regression_vector)
}
