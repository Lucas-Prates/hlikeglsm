build_regression_data = function(n_samples, X, Y){
  #' Builds a regression matrix for estimating beta
  #' X: n x n x p array
  #' Y: n x n adjacency matrix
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

build_Z_regression_vector = function(n_samples, Z){
  #' updated many times over.
  Z_regression_vector = matrix(NA, nrow = choose(n_samples, 2), ncol = 1)
  row_number = 0
  for(i in 1:(n_samples-1)){
    for(j in (i + 1):(n_samples)){
      row_number = row_number + 1
      Z_regression_vector[row_number] = Z[i, ] %*% Z[j, ]
    }
  }
  return(Z_regression_vector)
}

# build_XY_regression_data = function(
#   n_samples,
#   X,
#   Y
# ){
#   regression_data_list = list()
#   dim_X = dim(X)[3]
#   for(i in 1:n_samples){
#     X_i = matrix(nrow = n_samples - 1, ncol = dim_X)
#     Y_i = numeric(n_samples - 1)
#     nrow = 1
#     for(j in 1:n_samples){
#       if(j != i){
#         min_index = min(i, j)
#         max_index = max(i, j)
#         Y_i[nrow] = Y[min_index, max_index]
#         X_i[nrow, ] = X[min_index, max_index, ]
#         nrow = nrow + 1
#       }
#     }
#     regression_data_list[[i]] = list(X = X_i, Y = Y_i)
#   }
#   return(regression_data_list)
# }

