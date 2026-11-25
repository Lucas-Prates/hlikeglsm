/*
*** YEAR: 2026 COPYRIGHT HOLDER: hlikeglsm authors ***
 * Implements vectorization calculations for the hlikeglsm package.
 * The vectorization for Y (X) takes a n by n (n by n by p + 1) matrix (tensor)
 * and maps to a n choose 2 by 1 (n choose 2 by p + 1) vector (matrix).
 * Intuitively, the vectorization stacks the numbers (vectors) to the left of
 * the main diagonal in a single vector (matrix), effectively reducing the
 * dimension by 1.
 * Instead of accessing the elements providing two nodes indices, we access by
 * the value of the vectorization_map.
 *
 * Example: Let A be the matrix
 *
 * A = [a_{00}, a_{01}, a_{02}, a_{03}]
 *     [a_{10}, a_{11}, a_{12}, a_{13}]
 *     [a_{20}, a_{21}, a_{22}, a_{23}]
 *     [a_{30}, a_{31}, a_{32}, a_{33}],
 *
 * then its vectorized version is
 *
 * v(A) = [a_{01}]
 *        [a_{02}]
 *        [a_{03}]
 *        [a_{12}]
 *        [a_{13}]
 *        [a_{23}].
 *
 * The same holds for a 3d tensor, but a_{01} are vectors instead of numbers.
 */
#pragma once

#include <Rcpp.h>
#include "interaction.hpp"

// Given two node indices, map to the corresponding line the vectorization map
// transports that index. Note the indices must be between 1 and n_nodes,
// and it outputs an index between 1 and n_nodes (meaning that we must
// sum one when passing the arguments and subtract 1 from output)
// It was defined this way because I wanted to match the definition in the
// paper
int vectorization_map(
    const int& n_nodes,
    const int& node_index1,
    const int& node_index2
);


// Vectorizes the latent variables z matrix
// @param n_nodes Number of samples
// @param interaction_name Name of the interaction function
// @param z Matrix of latent variables z indexed nodewise
Rcpp::NumericVector vectorize_z(
  const int& n_nodes,
  const std::string& interaction_name,
  const Rcpp::NumericMatrix& z
);

void update_vectorized_z(
  Rcpp::NumericVector& vectorized_z,
  const Rcpp::NumericMatrix& z,
  const int& node,
  const int& n_nodes,
  const std::string& interaction_name
);

// Vectorizes X and Y
// @param n_nodes Number of samples
// @param interaction_name Name of the interaction function
// @param x R array of covariates indexed nodewise + variablewise, but given as
// a NumericVector
// @param y Matrix of dependent variables y indexed nodewise
Rcpp::List vectorize_xy(
    const int& n_nodes,
    const Rcpp::Nullable<Rcpp::NumericVector>& X__,
    const Rcpp::NumericMatrix& y
);

// Vectorized only Y (used in diagnostics)
Rcpp::List vectorize_y(
    const int& n_nodes,
    const Rcpp::NumericMatrix& y
);
