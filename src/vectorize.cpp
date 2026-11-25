#include <Rcpp.h>
#include "vectorize.hpp"
#include <algorithm>

int vectorization_map(
  const int& n_nodes,
  const int& node_index1,
  const int& node_index2
) {
  int i, j, mapped_index;
  i = std::min(node_index1, node_index2);
  j = std::max(node_index1, node_index2);
  mapped_index = ((n_nodes * (n_nodes - 1)) / 2) + (j - i);
  mapped_index -= ((n_nodes - i + 1) * (n_nodes - i) ) / 2;
  return mapped_index;
}

// [[Rcpp::export]]
Rcpp::NumericVector vectorize_z(
  const int& n_nodes,
  const std::string& interaction_name,
  const Rcpp::NumericMatrix& z
) {

  InteractionFunction interaction_function = create_interaction_function(interaction_name);
  int n_pairs = (n_nodes * (n_nodes - 1)) / 2;
  Rcpp::NumericVector z_interaction_vector(n_pairs);
  int row_number = 0;
  for (int i = 0; i < n_nodes; i++){
    for (int j = i + 1; j < n_nodes; j++){
      z_interaction_vector[row_number] = interaction_function(z, i, j);
      row_number++;
    }
  }
  return z_interaction_vector;
}

// [[Rcpp::export]]
void update_vectorized_z(
    Rcpp::NumericVector& vectorized_z,
    const Rcpp::NumericMatrix& z,
    const int& node,
    const int& n_nodes,
    const std::string& interaction_name
) {
  InteractionFunction interaction_function = create_interaction_function(interaction_name);
  int row_number;
  for (int i = 1; i < n_nodes + 1; i++) {
    if (i != node) {
      row_number = vectorization_map(n_nodes, node, i);
      vectorized_z[row_number - 1] = interaction_function(z, node - 1, i - 1);
    }
  }
}

// [[Rcpp::export]]
Rcpp::List vectorize_xy(
    const int& n_nodes,
    const Rcpp::Nullable<Rcpp::NumericVector>& X__,
    const Rcpp::NumericMatrix& y
) {
  const int n_nodes_squared = n_nodes * n_nodes;
  const int n_pairs = (n_nodes_squared - n_nodes) / 2;

  Rcpp::NumericVector X;
  Rcpp::NumericMatrix vectorized_x;
  Rcpp::IntegerVector dim_X;
  int dim;
  bool is_x_null = true;
  if (X__.isNotNull()) {
    X = Rcpp::NumericVector(X__);
    dim_X = X.attr("dim");
    dim = dim_X[2];
    vectorized_x = Rcpp::NumericMatrix(n_pairs, dim);
    is_x_null = false;
  }

  Rcpp::NumericVector vectorized_y(n_pairs);
  Rcpp::NumericMatrix indices_matrix(n_nodes, n_nodes - 1);

  int row_number{0}, index;
  for (int i = 0; i < n_nodes; i++) {
    for (int j = i + 1; j < n_nodes; j++) {
      vectorized_y[row_number] = y(i, j);
      if (!is_x_null) {
        for (int k = 0; k < dim; k++) {
          vectorized_x(row_number, k) = X[i + (n_nodes * j) + (k * n_nodes_squared)];
        }
      }
      index = vectorization_map(n_nodes, i + 1, j + 1);
      indices_matrix(i, j - 1) = index;
      indices_matrix(j, i) = index;
      row_number++;
    }
  }
  Rcpp::List output_list;
  output_list["x"] = vectorized_x;
  output_list["y"] = vectorized_y;
  output_list["node_indices_matrix"] = indices_matrix;
  output_list["is_x_null"] = is_x_null;
  return output_list;
}

// [[Rcpp::export]]
Rcpp::List vectorize_y(
    const int& n_nodes,
    const Rcpp::NumericMatrix& y
) {
  const int n_nodes_squared = n_nodes * n_nodes;
  const int n_pairs = (n_nodes_squared - n_nodes) / 2;

  Rcpp::NumericVector vectorized_y(n_pairs);
  Rcpp::NumericMatrix indices_matrix(n_nodes, n_nodes - 1);

  int row_number{0}, index;
  for (int i = 0; i < n_nodes; i++) {
    for (int j = i + 1; j < n_nodes; j++) {
      vectorized_y[row_number] = y(i, j);
      index = vectorization_map(n_nodes, i + 1, j + 1);
      indices_matrix(i, j - 1) = index;
      indices_matrix(j, i) = index;
      row_number++;
    }
  }
  Rcpp::List output_list;
  output_list["vectorized_y"] = vectorized_y;
  output_list["node_indices_matrix"] = indices_matrix;
  return output_list;
}
