#include "fitted_glsm.hpp"
#include "interaction.hpp"
#include "vectorize.hpp"

// [[Rcpp::export]]
Rcpp::NumericMatrix fitted_glsm(
    const Rcpp::NumericVector& x,
    const Rcpp::NumericMatrix& z,
    const std::string& y_distribution,
    const std::string& interaction_name,
    const int& n_samples,
    const Rcpp::NumericVector& beta,
    const double& intercept
) {
  Rcpp::IntegerVector dim_x = x.attr("dim");
  const int n_samples_squared = n_samples * n_samples;
  const int dim = dim_x[2];

  Rcpp::NumericMatrix fitted(n_samples, n_samples);
  InteractionFunction interaction = create_interaction_function(interaction_name);

  double param;
  for (int i = 0; i < n_samples; i++) {
    for (int j = i + 1; j < n_samples; j++) {
      param = intercept;
      for (int k = 0; k < dim; k++) {
        param += x[i + (n_samples * j) + (k * n_samples_squared) ] * beta[k];
      }
      param += interaction(z, i, j);

      // param is already the fitted value in the normal case
      if (y_distribution == "poisson") {
        param = std::exp(param);
      }
      if (y_distribution == "bernoulli") {
        param = std::exp(param);
        param /= (1 + param);
      }
      fitted(i, j) = param;
      fitted(j, i) = param;
    }
  }
  return fitted;
}

// Does the same as fitted_glsm, but returns in the vectorization
// notation (used by the diagnostics)
// [[Rcpp::export]]
Rcpp::NumericVector fitted_glsm_vectorized(
    const Rcpp::NumericVector& x,
    const Rcpp::NumericMatrix& z,
    const std::string& y_distribution,
    const std::string& interaction_name,
    const int& n_samples,
    const Rcpp::NumericVector& beta,
    const double& intercept
) {
  Rcpp::IntegerVector dim_x = x.attr("dim");
  const int n_samples_squared = n_samples * n_samples;
  const int n_pairs = (n_samples_squared - n_samples) / 2;
  const int dim = dim_x[2];

  Rcpp::NumericVector fitted(n_pairs);
  InteractionFunction interaction = create_interaction_function(interaction_name);

  int row_number{0};
  double param;
  for (int i = 0; i < n_samples; i++) {
    for (int j = i + 1; j < n_samples; j++) {
      param = intercept;
      for (int k = 0; k < dim; k++) {
        param += x[i + (n_samples * j) + (k * n_samples_squared) ] * beta[k];
      }
      param += interaction(z, i, j);

      // param is already the fitted value in the normal case
      if (y_distribution == "poisson") {
        param = std::exp(param);
      }
      if (y_distribution == "bernoulli") {
        param = std::exp(param);
        param /= (1 + param);
      }
      fitted[row_number] = param;
      row_number++;
    }
  }
  return fitted;
}
