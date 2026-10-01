#pragma once

#include <Rcpp.h>
#include <nloptrAPI.h>
#include "interaction.hpp"

struct OptimizationParameters {
  const int& node;
  const Rcpp::NumericVector& x_offset;
  const Rcpp::NumericVector& node_y;
  Rcpp::NumericMatrix& z;
  const int& dim;
  const int& n_samples;
  const double& sigma_z;
  const double& sigma_nre;
  const double& y_sd;
  const InteractionFunction& interaction_function;
  const std::string& interaction;
};

using ObjectiveFunction = nlopt_func;

Rcpp::List estimate_node_z(
    const int& node,
    const Rcpp::NumericVector& x_offset,
    const Rcpp::NumericVector& node_y,
    const Rcpp::NumericMatrix& z,
    const std::string& interaction,
    const std::string& y_distribution,
    const int& dim,
    const int& n_samples,
    const double& bound,
    const Rcpp::List& gamma,
    const double& y_sd
);

double compute_initial_function_value(
  const double* x,
  const std::string& interaction,
  const int& dim,
  const double& sigma_z,
  const double& sigma_nre
);


ObjectiveFunction create_objective_function(std::string y_distribution);

double bernoulli_optimization_function(
    unsigned int n,
    const double* x,
    double* grad,
    void *func_data
);

double poisson_optimization_function(
    unsigned int n,
    const double* x,
    double* grad,
    void *func_data
);

double normal_optimization_function(
    unsigned int n,
    const double* x,
    double* grad,
    void *func_data
);
