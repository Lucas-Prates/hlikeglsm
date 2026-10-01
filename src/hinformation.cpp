#include "hinformation.hpp"
#include "Rcpp.h"
#include "interaction.hpp"
#include "vectorize.hpp"

// [[Rcpp::export]]
Rcpp::NumericVector compute_weights(
    const int& n_samples,
    const Rcpp::NumericVector& x,
    const Rcpp::NumericMatrix& z,
    const double& intercept,
    const Rcpp::NumericVector& beta,
    const std::string& interaction,
    const std::string& y_distribution,
    const double& y_sd
) {
  const int n_samples_squared = n_samples * n_samples;
  const int n_pairs = (n_samples_squared - n_samples) / 2;
  Rcpp::IntegerVector dim_x = x.attr("dim");
  const int dim = dim_x[2];
  InteractionFunction interaction_function = create_interaction_function(interaction);

  Rcpp::NumericVector weights(n_pairs);
  double eta;
  int current_index = 0;
  for (int i = 0; i < n_samples; i++) {
    for (int j = i + 1; j < n_samples; j++) {
      if (y_distribution == "normal") {
        weights[current_index] = 1 / (y_sd * y_sd);
      }
      else {
        eta = intercept + interaction_function(z, i, j);
        for (int k = 0; k < dim; k++) {
          eta += x[i + (n_samples * j) + (k * n_samples_squared)] * beta[k];
        }

        if (y_distribution == "bernoulli") {
          weights[current_index] = exp(eta) / (1 + exp(eta));
          weights[current_index] *= (1 - weights[current_index]);
        }
        if (y_distribution == "poisson") {
          weights[current_index] = exp(eta);
        }
      }
      current_index++;
    }
  }
  return weights;
}

// Computes the H-information beta-beta term
// [[Rcpp::export]]
Rcpp::NumericMatrix compute_ibb (
    const int& n_samples,
    const Rcpp::NumericVector& x,
    const Rcpp::NumericVector& weights
) {
  const int n_samples_squared = n_samples * n_samples;
  Rcpp::IntegerVector dim_x = x.attr("dim");
  const int dim = dim_x[2];
  // first position is for the intercept
  int current_index;
  double x_k, x_r;
  Rcpp::NumericMatrix ibb(dim + 1, dim + 1);
  for (int k = 0; k < dim + 1; k++) {
    for (int r = 0; r < dim + 1; r++) {
      if (r < k) {ibb(k, r) = ibb(r, k);}
      else {
        ibb(k, r) = 0;
        for (int i = 0; i < n_samples; i++) {
          for (int j = i + 1; j < n_samples; j++) {
            current_index = vectorization_map(n_samples, i + 1, j + 1) - 1;
            if (k == 0) {x_k = 1;} // intercept x
            else {
              // k - 1 because we need to offset for the intercept
              x_k = x[i + (n_samples * j) + ((k - 1) * n_samples_squared)];
            }
            if (r == 0) {x_r = 1;} // intercept x
            else {
              // k - 1 because we need to offset for the intercept
              x_r = x[i + (n_samples * j) + ((r - 1) * n_samples_squared)];
            }

            ibb(k, r) += x_k * weights[current_index] * x_r;
          }
        }
      }
    }
  }
  return ibb;
}


// Computes the H-information beta-z term
// [[Rcpp::export]]
Rcpp::NumericMatrix compute_ibz (
    const int& n_samples,
    const Rcpp::NumericVector& x,
    const Rcpp::NumericMatrix& z,
    const Rcpp::NumericVector& weights,
    const std::string interaction
) {
  const int n_samples_squared = n_samples * n_samples;
  Rcpp::IntegerVector dim_x = x.attr("dim");
  const int dim = dim_x[2];
  const int dim_z = z.ncol();
  Rcpp::NumericMatrix ibz(dim + 1, n_samples * dim_z);

  InteractionFunctionGrad interaction_grad = create_interaction_functionGrad(interaction);
  int current_index;
  int z_index_begin;
  Rcpp::NumericVector grad(dim_z);
  double x_k;
  for (int k = 0; k < dim + 1; k++) {
    for (int i = 0; i < n_samples; i++) {
      z_index_begin = i * dim_z;
      for (int s = 0; s < dim_z; s++) {
        ibz(k, z_index_begin + s) = 0;
      }
      for (int j = 0; j < n_samples; j++) {
        if (i == j) {continue;}
        grad = interaction_grad(z, i, j);
        current_index = vectorization_map(n_samples, i + 1, j + 1) - 1;
        if (k == 0) {x_k = 1;} // intercept x
        else {
          // k - 1 because we need to offset for the intercept
          x_k = x[i + (n_samples * j) + ((k - 1) * n_samples_squared)];
        }
        for (int s = 0; s < dim_z; s++) {
          ibz(k, z_index_begin + s) += x_k * weights[current_index] * grad[s];
        }
      }
    }
  }
  return ibz;
}

// Computes the H-information z-z term
// [[Rcpp::export]]
Rcpp::NumericMatrix compute_izz (
    const int& n_samples,
    const Rcpp::NumericMatrix& z,
    const Rcpp::NumericVector& weights,
    const std::string interaction,
    const double& sigma_z,
    const double& sigma_nre
) {
  const int dim_z = z.ncol();
  Rcpp::NumericMatrix izz(n_samples * dim_z, n_samples * dim_z);

  Rcpp::NumericVector grad_z_i, grad_z_j;
  InteractionFunctionGrad interaction_grad = create_interaction_functionGrad(interaction);
  int current_index;
  int z_index_begin_i, z_index_begin_j;
  Rcpp::NumericVector grad(dim_z);
  double grad_product;

  // Computes off-diagonal terms
  for (int i = 0; i < n_samples; i++) {
    for (int j = 0; j < n_samples; j++) {
      if (i == j) {continue;} // skips diagonal terms computed later
      z_index_begin_i = i * dim_z;
      z_index_begin_j = j * dim_z;
      if (j < i) {
        for (int k = 0; k < dim_z; k++) {
          for (int r = 0; r < dim_z; r++) {
            izz(z_index_begin_i + k, z_index_begin_j + r) = izz(z_index_begin_j + r, z_index_begin_i + k);
          }
        }
      }
      else{
        current_index = vectorization_map(n_samples, i + 1, j + 1) - 1;
        grad_z_i = interaction_grad(z, i, j);
        grad_z_j = interaction_grad(z, j, i);

        z_index_begin_i = i * dim_z;
        z_index_begin_j = j * dim_z;
        for (int k = 0; k < dim_z; k++) {
          for (int r = 0; r < dim_z; r++) {
            grad_product = grad_z_i[k] * grad_z_j[r];
            izz(z_index_begin_i + k, z_index_begin_j + r) = weights[current_index] * grad_product;
          }
        }
      }
    }
  }

  // Compute diagonal terms
  double var_z = sigma_z * sigma_z, var_nre = sigma_nre * sigma_nre;
  for (int i = 0; i < n_samples; i++) {
    z_index_begin_i = i * dim_z;
    for (int k = 0; k < dim_z; k++) {
      for (int r = 0; r < dim_z; r++) {
        if (r == k) {
          // this is the contribution from the double derivative of the log of
          // the distribution of z (spherical normal)
          if ((interaction == "nre_euclidean") || (interaction == "nre_inner_product")) {
            if (r == 0) {
              izz(z_index_begin_i + k, z_index_begin_i + r) = 1 / var_nre;
            } else {
              izz(z_index_begin_i + k, z_index_begin_i + r) = 1 / var_z;
            }
          } else if (interaction == "nre") {
              izz(z_index_begin_i + k, z_index_begin_i + r) = 1 / var_nre;
          } else {
            izz(z_index_begin_i + k, z_index_begin_i + r) = 1 / var_z;
          }
        } else {
          izz(z_index_begin_i + k, z_index_begin_i + r) = 0;
        }
      }
    }
    for (int j = 0; j < n_samples; j++) {
      if (i == j) {continue;}
      current_index = vectorization_map(n_samples, i + 1, j + 1) - 1;
      grad_z_i = interaction_grad(z, i, j);
      for (int k = 0; k < dim_z; k++) {
        for (int r = 0; r < dim_z; r++) {
          grad_product = grad_z_i[k] * grad_z_i[r];
          izz(z_index_begin_i + k, z_index_begin_i + r) += weights[current_index] * grad_product;
        }
      }
    }
  }
  return izz;
}
