#' Transforms X and Y to regression data format
#'
#' @param n_samples Number of nodes
#' @param X Covariate array (n, n, p)
#' @param Y Adjacency matrix
#'
#' @return A list containing three elements:
#' Y_regression_vector: a (n * (n-1) / 2) dimensional vector of the binary
#' target
#' X_regression_matrix: a (n * (n-1) / 2, p) matrix of covariates
#' node_indices_matrix: a matrix whose i-th row contains all observations
#' indices in regression form that correspond to the i-th node. Note that
#' entry (i, j) does *NOT* correspond to the observation index associated
#' between node i and node j.
#' @export
build_regression_data = function(n_samples, X, Y){
  dim_X = dim(X)[3]
  X_regression_matrix = matrix(NA, nrow = choose(n_samples, 2), ncol = dim_X)
  Y_regression_vector = matrix(NA, nrow = choose(n_samples, 2), ncol = 1)

  # we need to know which indices of the regression matrices are associated to
  # which samples. Each row of this matrix provides the indices that are associate
  # with the node with index given by the row
  node_indices_matrix = matrix(NA, nrow = n_samples, ncol = n_samples - 1)

  # used to make it easy to insert elements in node_indices_matrix
  node_insertion_col = numeric(n_samples)


  row_number = 0
  for(i in 1:(n_samples-1)){
    for(j in (i + 1):(n_samples)){
      row_number = row_number + 1
      Y_regression_vector[row_number] = Y[i, j]
      X_regression_matrix[row_number, ] = X[i, j, ]
      #node_indices_matrix[[i]][[j - i]] = row_number
      node_insertion_col[i] = node_insertion_col[i] + 1
      node_indices_matrix[i, node_insertion_col[i]] = row_number
      node_insertion_col[j] = node_insertion_col[j] + 1
      node_indices_matrix[j, node_insertion_col[j]] = row_number
    }
  }
  XY_info = list(
    X_regression_matrix = X_regression_matrix,
    Y_regression_vector = Y_regression_vector,
    node_indices_matrix = node_indices_matrix
  )
  return(XY_info)
}

#' Transforms Z into regression data format
#'
#' @param n_samples Number of samples
#' @param Z Latent variables matrix (n, d)
#'
#' @return A vector (n * (n-1) / 2) containing the value of the similarities
#' between Z. The row number associated with similarity(Z_i, Z_j) can be
#' obtained from 'node_indices_matrix' computed in 'build_regression_data'.
#' @export
build_Z_regression_vector = function(n_samples, similarity, Z){
  Z_regression_vector = numeric(choose(n_samples, 2))
  row_number = 0
  similarity_function = create_similarity_function(similarity)
  for(i in 1:(n_samples-1)){
    for(j in (i + 1):(n_samples)){
      row_number = row_number + 1
      Z_regression_vector[row_number] = similarity_function(Z[i, ], Z[j, ])
    }
  }
  return(Z_regression_vector)
}
