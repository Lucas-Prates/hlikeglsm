#include "Rcpp.h"

Rcpp::NumericMatrix sample_glsm_y(
  const int& n_samples,
  const std::string& interaction,
  const std::string& y_distribution,
  const Rcpp::NumericVector& x,
  const Rcpp::NumericVector& z,
  const double& intercept,
  const Rcpp::NumericVector& beta,
  const Rcpp::NumericVector& aux
);
