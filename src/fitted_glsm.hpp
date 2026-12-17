#pragma once

#include <Rcpp.h>
#include "string"

Rcpp::NumericMatrix fitted_glsm(
  const Rcpp::Nullable<Rcpp::NumericVector>& X__,
  const Rcpp::NumericMatrix& z,
  const std::string& y_distribution,
  const std::string& interaction_name,
  const int& n_nodes,
  const Rcpp::Nullable<Rcpp::NumericVector>& coefficients__
);

// Does the same as fitted_glsm, but returns in the vectorization
// notation (used by the diagnostics)
Rcpp::NumericVector predict_glsm_vectorized(
  const Rcpp::Nullable<Rcpp::NumericVector>& X__,
  const Rcpp::NumericMatrix& z,
  const std::string& y_distribution,
  const std::string& interaction_name,
  const int& n_nodes,
  const Rcpp::Nullable<Rcpp::NumericVector>& coefficients__
);
