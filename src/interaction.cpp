#include "interaction.hpp"
#include <Rcpp.h>

//-------------------------------
// Interactions functions and gradients

//----
// Euclidean
double EuclideanInteraction(
  const Rcpp::NumericMatrix& z,
  const int& i,
  const int& j
) {
  double value{0.0}, diff;
  int dim = z.ncol();
  for (int k = 0; k < dim ; k++) {
    diff = z(i, k) - z(j, k);
    value += diff * diff;
  }
  value = -value;
  return value;
}

Rcpp::NumericVector EuclideanInteractionGrad(
  const Rcpp::NumericMatrix& z,
  const int& i,
  const int& j
) {
  int dim = z.ncol();
  Rcpp::NumericVector grad(dim);
  for (int k = 0; k < dim ; k++) {
    grad[k] = (-2) * (z(i, k) - z(j, k));
  }
  return grad;
}

//----
// Inner Product
double InnerProductInteraction(
  const Rcpp::NumericMatrix& z,
  const int& i,
  const int& j
) {
  double value{0.0};
  int dim = z.ncol();
  for (int k = 0; k < dim ; k++) {
    value += z(i, k) * z(j, k);
  }
  return value;
}
Rcpp::NumericVector InnerProductInteractionGrad(
    const Rcpp::NumericMatrix& z,
    const int& i,
    const int& j
) {
  int dim = z.ncol();
  Rcpp::NumericVector grad(dim);
  for (int k = 0; k < dim ; k++) {
    grad[k] = z(j, k);
  }
  return grad;
}

//----
// Node Random Effect
double NreInteraction(
    const Rcpp::NumericMatrix& z,
    const int& i,
    const int& j
) {
  double value = z(i, 0) + z(j, 0);
  return value;
}

Rcpp::NumericVector NreInteractionGrad(
    const Rcpp::NumericMatrix& z,
    const int& i,
    const int& j
) {
  Rcpp::NumericVector grad(1);
  grad[0] = 1;
  return grad;
}

//----
// Node Random Effect + Euclidean
double NreEuclideanInteraction(
    const Rcpp::NumericMatrix& z,
    const int& i,
    const int& j
) {
  double diff;
  const int dim = z.ncol();
  double value = 0.0;
  for (int k = 1; k < dim ; k++) {
    diff = z(i, k) - z(j, k);
    value += diff * diff;
  }
  value = - value;
  value += z(i, 0) + z(j, 0);
  return value;
}

Rcpp::NumericVector NreEuclideanInteractionGrad(
    const Rcpp::NumericMatrix& z,
    const int& i,
    const int& j
) {
  int dim = z.ncol();
  Rcpp::NumericVector grad(dim);
  grad[0] = 1;
  for (int k = 1; k < dim ; k++) {
    grad[k] = (-2) * (z(i, k) - z(j, k));
  }
  return grad;
}

//----
// Node Random Effect + InnerProduct
double NreInnerProductInteraction(
    const Rcpp::NumericMatrix& z,
    const int& i,
    const int& j
) {
  int dim = z.ncol();
  double value = z(i, 0) + z(j, 0);
  for (int k = 1; k < dim ; k++) {
    value += z(i, k) * z(j, k);
  }
  return value;
}

Rcpp::NumericVector NreInnerProductInteractionGrad(
    const Rcpp::NumericMatrix& z,
    const int& i,
    const int& j
) {
  int dim = z.ncol();
  Rcpp::NumericVector grad(dim);
  grad[0] = 1;
  for (int k = 1; k < dim ; k++) {
    grad[k] = z(j, k);
  }
  return grad;
}

//-------------------------------

InteractionFunction create_interaction_function(
  const std::string& interaction_name
)
{
  if (interaction_name == "euclidean") {return EuclideanInteraction;}
  if (interaction_name == "inner_product") {return InnerProductInteraction;}
  if (interaction_name == "nre") {return NreInteraction;}
  if (interaction_name == "nre_euclidean") {return NreEuclideanInteraction;}
  if (interaction_name == "nre_inner_product") {return NreInnerProductInteraction;}
  Rcpp::stop("Unknown interaction");
}


InteractionFunctionGrad create_interaction_functionGrad(
    const std::string& interaction_name
)
{
  if (interaction_name == "euclidean") {return EuclideanInteractionGrad;}
  if (interaction_name == "inner_product") {return InnerProductInteractionGrad;}
  if (interaction_name == "nre") {return NreInteractionGrad;}
  if (interaction_name == "nre_euclidean") {return NreEuclideanInteractionGrad;}
  if (interaction_name == "nre_inner_product") {return NreInnerProductInteractionGrad;}
  Rcpp::stop("Unknown interaction");
}
