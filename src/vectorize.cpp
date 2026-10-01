#include <Rcpp.h>
#include "vectorize.hpp"
#include <algorithm>

int vectorization_map(
  const int& n_samples,
  const int& node_index1,
  const int& node_index2
) {
  int i, j, mapped_index;
  i = std::min(node_index1, node_index2);
  j = std::max(node_index1, node_index2);
  mapped_index = ((n_samples * (n_samples - 1)) / 2) + (j - i);
  mapped_index -= ((n_samples - i + 1) * (n_samples - i) ) / 2;
  return mapped_index;
}

// [[Rcpp::export]]
Rcpp::NumericVector vectorize_z(
  const int& n_samples,
  const std::string& interaction_name,
  const Rcpp::NumericMatrix& z
) {

  InteractionFunction interaction_function = create_interaction_function(interaction_name);
  int n_pairs = (n_samples * (n_samples - 1)) / 2;
  Rcpp::NumericVector z_interaction_vector(n_pairs);
  int row_number = 0;
  for (int i = 0; i < n_samples; i++){
    for (int j = i + 1; j < n_samples; j++){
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
    const int& n_samples,
    const std::string& interaction_name
) {
  InteractionFunction interaction_function = create_interaction_function(interaction_name);
  int row_number;
  for (int i = 1; i < n_samples + 1; i++) {
    if (i != node) {
      row_number = vectorization_map(n_samples, node, i);
      vectorized_z[row_number - 1] = interaction_function(z, node - 1, i - 1);
    }
  }
}

// [[Rcpp::export]]
Rcpp::List vectorize_xy(
    const int& n_samples,
    const Rcpp::NumericVector& x,
    const Rcpp::NumericMatrix& y
) {
  Rcpp::IntegerVector dim_x = x.attr("dim");
  const int n_samples_squared = n_samples * n_samples;
  const int n_pairs = (n_samples_squared - n_samples) / 2;
  const int dim = dim_x[2];

  // we use dim + 1 because we add the intercept to x
  Rcpp::NumericMatrix vectorized_x(n_pairs, dim + 1);
  Rcpp::NumericVector vectorized_y(n_pairs);
  Rcpp::NumericMatrix indices_matrix(n_samples, n_samples - 1);

  int row_number{0}, index;
  for (int i = 0; i < n_samples; i++) {
    for (int j = i + 1; j < n_samples; j++) {
      vectorized_y[row_number] = y(i, j);
      vectorized_x(row_number, 0) = 1; // intercept term
      for (int k = 0; k < dim; k++) {
        vectorized_x(row_number, k + 1) = x[i + (n_samples * j) + (k * n_samples_squared) ];
      }
      index = vectorization_map(n_samples, i + 1, j + 1);
      indices_matrix(i, j - 1) = index;
      indices_matrix(j, i) = index;
      row_number++;
    }
  }
  Rcpp::List output_list;
  output_list["vectorized_x"] = vectorized_x;
  output_list["vectorized_y"] = vectorized_y;
  output_list["node_indices_matrix"] = indices_matrix;
  return output_list;
}

// [[Rcpp::export]]
Rcpp::List vectorize_y(
    const int& n_samples,
    const Rcpp::NumericMatrix& y
) {
  const int n_samples_squared = n_samples * n_samples;
  const int n_pairs = (n_samples_squared - n_samples) / 2;

  Rcpp::NumericVector vectorized_y(n_pairs);
  Rcpp::NumericMatrix indices_matrix(n_samples, n_samples - 1);

  int row_number{0}, index;
  for (int i = 0; i < n_samples; i++) {
    for (int j = i + 1; j < n_samples; j++) {
      vectorized_y[row_number] = y(i, j);
      index = vectorization_map(n_samples, i + 1, j + 1);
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
