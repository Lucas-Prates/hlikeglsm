#include "fitted_glsm.hpp"
#include "interaction.hpp"
#include "vectorize.hpp"

// [[Rcpp::export]]
Rcpp::NumericMatrix fitted_glsm(
    const Rcpp::Nullable<Rcpp::NumericVector>& X__,
    const Rcpp::NumericMatrix& z,
    const std::string& y_distribution,
    const std::string& interaction_name,
    const int& n_nodes,
    const Rcpp::Nullable<Rcpp::NumericVector>& coefficients__
) {
  Rcpp::NumericVector X;
  Rcpp::NumericVector coefficients;
  int dim = 0;
  if(X__.isNotNull()) {
    X = Rcpp::NumericVector(X__);
    Rcpp::IntegerVector dim_X = X.attr("dim");
    dim = dim_X[2];
  }
  if(coefficients__.isNotNull()) {
    coefficients = Rcpp::NumericVector(coefficients__);
  }

  Rcpp::NumericMatrix fitted(n_nodes, n_nodes);
  InteractionFunction interaction = create_interaction_function(interaction_name);
  const int n_nodes_squared = n_nodes * n_nodes;
  const int n_pairs = (n_nodes_squared - n_nodes) / 2;

  double param;
  for (int i = 0; i < n_nodes; i++) {
    for (int j = i + 1; j < n_nodes; j++) {
      param = interaction(z, i, j);
      if (dim > 0) {
        for (int k = 0; k < dim; k++) {
          param += X[i + (n_nodes * j) + (k * n_nodes_squared) ] * coefficients[k];
        }
      }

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
    const Rcpp::Nullable<Rcpp::NumericVector>& X__,
    const Rcpp::NumericMatrix& z,
    const std::string& y_distribution,
    const std::string& interaction_name,
    const int& n_nodes,
    const Rcpp::Nullable<Rcpp::NumericVector>& coefficients__
) {


  Rcpp::NumericVector X;
  Rcpp::NumericVector coefficients;
  int dim = 0;
  if(X__.isNotNull()) {
    X = Rcpp::NumericVector(X__);
    Rcpp::IntegerVector dim_X = X.attr("dim");
    dim = dim_X[2];
  }
  if(coefficients__.isNotNull()) {
    coefficients = Rcpp::NumericVector(coefficients__);
  }


  const int n_nodes_squared = n_nodes * n_nodes;
  const int n_pairs = (n_nodes_squared - n_nodes) / 2;

  Rcpp::NumericVector fitted(n_pairs);
  InteractionFunction interaction = create_interaction_function(interaction_name);

  int row_number{0};
  double param;
  for (int i = 0; i < n_nodes; i++) {
    for (int j = i + 1; j < n_nodes; j++) {
      param = interaction(z, i, j);
      if (dim > 0) {
        for (int k = 0; k < dim; k++) {
          param += X[i + (n_nodes * j) + (k * n_nodes_squared) ] * coefficients[k];
        }
      }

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
