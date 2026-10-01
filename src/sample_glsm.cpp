#include "sample_glsm.hpp"
#include "interaction.hpp"

// [[Rcpp::export]]
Rcpp::NumericMatrix sample_glsm_y(
    const int& n_samples,
    const std::string& interaction,
    const std::string& y_distribution,
    const Rcpp::NumericVector& x,
    const Rcpp::NumericMatrix& z,
    const double& intercept,
    const Rcpp::NumericVector& beta,
    const Rcpp::NumericVector& aux
) {
  InteractionFunction interaction_function = create_interaction_function(interaction);
  Rcpp::IntegerVector dim_x = x.attr("dim");
  const int dim = dim_x[2];
  const int n_samples_squared = n_samples * n_samples;

  Rcpp::NumericMatrix y(n_samples, n_samples);

  double eta, param;
  int current_index = 0;
  for (int i = 0; i < n_samples; i++) {
    y(i, i) = 0;
    for (int j = i + 1; j < n_samples; j++) {
      eta = intercept + interaction_function(z, i, j);
      for (int k = 0; k < dim; k++) {
        eta += x[i + (n_samples * j) + (k * n_samples_squared) ] * beta[k];
      }

      if (y_distribution == "bernoulli") {
        param = exp(eta) / (1 + exp(eta));
        if (aux[current_index] < param) {y(i, j) = 1;} else {y(i, j) = 0;}
      }
      // in this case we have to call R slow rpois :/
      if (y_distribution == "poisson") {
        param = exp(eta);
        y(i, j) = Rcpp::rpois(1, param)[0];
      }
      if (y_distribution == "normal") {
        y(i, j) = eta + aux[current_index];
      }
      y(j, i) = y(i, j);
      current_index++;
    }
  }

  return y;
}
