#include "Rcpp.h"


// Computes the weights that multiply the entries of the
// h-information matrix
Rcpp::NumericVector compute_weights(
  const int& n_samples,
  const Rcpp::NumericVector& x,
  const Rcpp::NumericMatrix& z,
  const double& intercept,
  const Rcpp::NumericVector& beta,
  const std::string& interaction,
  const std::string& y_distribution,
  const double& y_sd
);

// Computes the H-information beta-beta term
Rcpp::NumericMatrix compute_ibb (
    const int& n_samples,
    const Rcpp::NumericVector& x,
    const Rcpp::NumericVector& weights
);

// Computes the H-information beta-z term
Rcpp::NumericMatrix compute_ibz (
    const int& n_samples,
    const Rcpp::NumericVector& x,
    const Rcpp::NumericMatrix& z,
    const Rcpp::NumericVector& weights,
    const std::string interaction
);

// Computes the H-information z-z term
Rcpp::NumericMatrix compute_izz (
    const int& n_samples,
    const Rcpp::NumericMatrix& z,
    const Rcpp::NumericVector& weights,
    const std::string interaction,
    const double& sigma_z,
    const double& sigma_nre
);
