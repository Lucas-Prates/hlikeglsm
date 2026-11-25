#include "Rcpp.h"

Rcpp::NumericMatrix sample_glsm_y(
  const int& n_nodes,
  const std::string& interaction,
  const std::string& y_distribution,
  const Rcpp::Nullable<Rcpp::NumericVector>& X__,
  const Rcpp::NumericVector& z,
  const Rcpp::Nullable<Rcpp::NumericVector>& coefficients__,
  const Rcpp::NumericVector& aux
);
