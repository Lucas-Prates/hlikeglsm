#include "sample_glsm.hpp"
#include "interaction.hpp"

// [[Rcpp::export]]
Rcpp::NumericMatrix sample_glsm_y(
    const int& n_nodes,
    const std::string& interaction,
    const std::string& y_distribution,
    const Rcpp::Nullable<Rcpp::NumericVector>& X__,
    const Rcpp::NumericMatrix& z,
    const Rcpp::Nullable<Rcpp::NumericVector>& coefficients__,
    const Rcpp::NumericVector& aux
) {
  int dim = 0;
  Rcpp::NumericVector X;
  Rcpp::NumericVector coefficients;
  if(X__.isNotNull()) {
    X = Rcpp::NumericVector(X__);
    Rcpp::IntegerVector dim_X = X.attr("dim");
    dim = dim_X[2];
  }
  if(coefficients__.isNotNull()) {
    coefficients = Rcpp::NumericVector(coefficients__);
  }



  InteractionFunction interaction_function = create_interaction_function(interaction);
  const int n_nodes_squared = n_nodes * n_nodes;

  Rcpp::NumericMatrix y(n_nodes, n_nodes);

  double eta = 0, param;
  int current_index = 0;
  for (int i = 0; i < n_nodes; i++) {
    y(i, i) = 0;
    for (int j = i + 1; j < n_nodes; j++) {
      eta = interaction_function(z, i, j);
      if (dim > 0) {
        for (int k = 0; k < dim; k++) {
          eta += X[i + (n_nodes * j) + (k * n_nodes_squared) ] * coefficients[k];
        }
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
