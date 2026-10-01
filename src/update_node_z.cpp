#include <Rcpp.h>
#include <nloptrAPI.h>
#include "update_node_z.hpp"
#include "interaction.hpp"



// [[Rcpp::export]]
Rcpp::List estimate_node_z(
  const int& node,
  const Rcpp::NumericVector& x_offset,
  const Rcpp::NumericVector& node_y,
  Rcpp::NumericMatrix& z, // the node row is changed
  const std::string& interaction,
  const std::string& y_distribution,
  const int& dim,
  const int& n_samples,
  const double& bound,
  const Rcpp::List& gamma,
  const double& y_sd
) {
  // TODO: replace this constant by a parameter
  int MAX_EVAL = 400;

  bool converged;
  std::vector<double> new_z(dim);
  double function_max_value;
  double sigma_z{1.0}, sigma_nre{1.0};

  if ((interaction == "nre_inner_product") || (interaction == "nre_euclidean")) {
    sigma_z = gamma["sd"];
    sigma_nre = gamma["nre_sd"];
  } else if (interaction == "nre") {
    sigma_nre = gamma["nre_sd"];
  } else {
    sigma_z = gamma["sd"];
  }

  // I test several optimizers, this is the most stable for my problem
  nlopt_opt opt = nlopt_create(NLOPT_LN_BOBYQA, dim);

  nlopt_set_lower_bounds1(opt, -bound);
  nlopt_set_upper_bounds1(opt, bound);

  // initializes z
  // small value to correct for boundary conditions
  double EPSILON = 1e-7;
  for (int i = 0; i < dim; i++) {
    new_z[i] = z(node - 1, i);
    // enforces constraint coordinate-wise to avoid nlopt failing to update
    if (new_z[i] < -bound) {new_z[i] = -bound + EPSILON;}
    if (new_z[i] > bound) {new_z[i] = bound - EPSILON;}
  }

  nlopt_set_maxeval(opt, MAX_EVAL);
  nlopt_set_xtol_rel(opt, 1e-4);


  InteractionFunction interaction_function = create_interaction_function(interaction);
  // sets up the function optimization parameters
  OptimizationParameters func_data{
    node,
    x_offset,
    node_y,
    z,
    dim,
    n_samples,
    sigma_z,
    sigma_nre,
    y_sd,
    interaction_function,
    interaction
  };
  ObjectiveFunction obj_func = create_objective_function(y_distribution);

  nlopt_set_max_objective(opt, obj_func, &func_data);
  nlopt_result result;
  result = nlopt_optimize(opt, &(new_z[0]), &function_max_value);
  // TODO: remove this debugging code after it works properly
  if (
    (result == NLOPT_SUCCESS) ||
    (result == NLOPT_XTOL_REACHED) ||
    (result == NLOPT_FTOL_REACHED) ||
    (result == NLOPT_ROUNDOFF_LIMITED)
  ) {
    converged = true;
  } else {
    converged = false;
  }

  Rcpp::List optimization_list;
  optimization_list["solution"] = new_z;
  optimization_list["objective_value"] = function_max_value;
  optimization_list["converged"] = converged;
  nlopt_destroy(opt);

  return optimization_list;
}


ObjectiveFunction create_objective_function(std::string y_distribution) {
  if (y_distribution == "bernoulli") {
    return bernoulli_optimization_function;
  }
  if (y_distribution == "poisson") {
    return poisson_optimization_function;
  }
  if (y_distribution == "normal") {
    return normal_optimization_function;
  }
  Rcpp::stop("No valid interaction function for the z optmizer!");
}


double compute_initial_function_value(
    const double* x,
    const std::string& interaction,
    const int& dim,
    const double& sigma_z,
    const double& sigma_nre
) {
  double function_value{0.0};
  if (interaction == "nre") {
    function_value = (x[0] * x[0]) / ((2 * sigma_nre * sigma_nre) + 1);
  } else if ((interaction == "nre_inner_product") || (interaction == "nre_euclidean")) {
    // adds first non nre part
    for (int i = 1; i < dim; i++) {function_value += x[i] * x[i];}
    function_value /= ((2 * sigma_z * sigma_z) + 1);
    // adds nre part
    function_value += (x[0] * x[0]) / ((2 * sigma_nre * sigma_nre) + 1);
  } else {
    for (int i = 0; i < dim; i++) {function_value += x[i] * x[i];}
    function_value /= ((2 * sigma_z * sigma_z) + 1);
  }

  function_value = - function_value;
  return function_value;
}



// ############################################################
// ### Implementations of the optimization for each family ####

// BERNOULLI
double bernoulli_optimization_function(
    unsigned int n,
    const double* x,
    double* grad,
    void *func_data
) {
  double function_value, eta, prob;
  // probability minimum value (maximum value 1-thr) to avoid numerical problems
  double PROB_THR = 1e-4;
  OptimizationParameters *params = static_cast<OptimizationParameters*>(func_data);
  int node_index = (params->node - 1), dim = params->dim, n_samples = params->n_samples;

  function_value = compute_initial_function_value(
    x,
    params->interaction,
    dim,
    params->sigma_z,
    params->sigma_nre
  );
  for (int i = 0; i < dim; i++) {
    // this is a bit bizarre (criminal actually), but we change the node - 1
    // row of the z matrix so we can call the interaction function with the x
    // variable being optimized :P horrible design choice
    params->z(node_index, i) = x[i];
  }

  int current_index{0};
  for (int k = 0; k < n_samples; k++) {
    if (k != node_index) {
      // computes function value
      eta = params->x_offset[current_index] ;
      eta += params->interaction_function(params->z, node_index, k);
      prob = std::exp(eta) / (1 + std::exp(eta));
      prob = std::min(std::max(PROB_THR, prob), 1 - PROB_THR);
      // y is either 0 or 1 :)
      if (params->node_y[current_index]) {
        function_value += std::log(prob);
      }
      else {
        function_value += std::log(1 - prob);
      }

      current_index++;
    }
  }

  return function_value;
}

// POISSON
double poisson_optimization_function(
    unsigned int n,
    const double* x,
    double* grad,
    void *func_data
) {
  double function_value, eta, lambda;
  // probability minimum value (maximum value 1-thr) to avoid numerical problems
  OptimizationParameters *params = static_cast<OptimizationParameters*>(func_data);
  int node_index = (params->node - 1), dim = params->dim, n_samples = params->n_samples;

  function_value = compute_initial_function_value(
    x,
    params->interaction,
    dim,
    params->sigma_z,
    params->sigma_nre
  );
  for (int i = 0; i < dim; i++) {
    // this is a bit bizarre (criminal actually), but we change the node - 1
    // row of the z matrix so we can call the interaction function with the x
    // variable being optimized :P horrible design choice
    params->z(node_index, i) = x[i];
  }

  int current_index{0};
  for (int k = 0; k < n_samples; k++) {
    if (k != node_index) {
      // computes function value
      eta = params->x_offset[current_index];
      eta += params->interaction_function(params->z, node_index, k);
      lambda = exp(eta);
      function_value += (-lambda) + (params->node_y[current_index] * eta);

      current_index++;
    }
  }

  return function_value;
}

// NORMAL
double normal_optimization_function(
    unsigned int n,
    const double* x,
    double* grad,
    void *func_data
) {
  double function_value, function_neg_value_loop, eta, squared_diff;
  // probability minimum value (maximum value 1-thr) to avoid numerical problems
  OptimizationParameters *params = static_cast<OptimizationParameters*>(func_data);
  int node_index = (params->node - 1), dim = params->dim, n_samples = params->n_samples;

  function_value = compute_initial_function_value(
    x,
    params->interaction,
    dim,
    params->sigma_z,
    params->sigma_nre
  );
  double var_y = params->y_sd * params->y_sd;
  for (int i = 0; i < dim; i++) {
    // this is a bit bizarre (criminal actually), but we change the node - 1
    // row of the z matrix so we can call the interaction function with the x
    // variable being optimized :P horrible design choice
    params->z(node_index, i) = x[i];
  }

  int current_index{0};
  // negative function value in the loop
  function_neg_value_loop = 0.0;
  for (int k = 0; k < n_samples; k++) {
    if (k != node_index) {
      // computes function value
      eta = params->x_offset[current_index] ;
      eta += params->interaction_function(params->z, node_index, k);
      squared_diff = params->node_y[current_index] - eta;
      squared_diff *= squared_diff;
      function_neg_value_loop += squared_diff;
      current_index++;
    }
  }
  function_neg_value_loop /= (2 * var_y);
  function_value -= function_neg_value_loop;

  return function_value;
}
// ############################################################
