/*
 *** YEAR: 2026 COPYRIGHT HOLDER: hlikeglsm authors ***
 * Implements the interaction function calculations
 */
#pragma once

#include <Rcpp.h>

// uses InteractionFunction as an alias to a pointer of a function with the
// signature below
using InteractionFunction = double (*)(
  const Rcpp::NumericMatrix&,
  const int&,
  const int&
);

// uses InteractionFunctionGrad as an alias to a pointer of a function with the
// signature below
using InteractionFunctionGrad = Rcpp::NumericVector (*)(
  const Rcpp::NumericMatrix&,
  const int&,
  const int&
);

// Euclidean
double EuclideanInteraction(
  const Rcpp::NumericMatrix& z,
  const int& i,
  const int& j
);

Rcpp::NumericVector EuclideanInteractionGrad(
  const Rcpp::NumericMatrix& z,
  const int& i,
  const int& j
);

// Inner product
double InnerProductInteraction(
  const Rcpp::NumericMatrix& z,
  const int& i,
  const int& j
);

Rcpp::NumericVector InnerProductInteractionGrad(
  const Rcpp::NumericMatrix& z,
  const int& i,
  const int& j
);

// Node Random Effect
double NreInteraction(
    const Rcpp::NumericMatrix& z,
    const int& i,
    const int& j
);

Rcpp::NumericVector NreInteractionGrad(
    const Rcpp::NumericMatrix& z,
    const int& i,
    const int& j
);

// Node Random Effect + Euclidean
double NreEuclideanInteraction(
    const Rcpp::NumericMatrix& z,
    const int& i,
    const int& j
);

Rcpp::NumericVector NreEuclideanInteractionGrad(
    const Rcpp::NumericMatrix& z,
    const int& i,
    const int& j
);

// Node Random Effect + InnerProduct
double NreInnerProductInteraction(
    const Rcpp::NumericMatrix& z,
    const int& i,
    const int& j
);

Rcpp::NumericVector NreInnerProductInteractionGrad(
    const Rcpp::NumericMatrix& z,
    const int& i,
    const int& j
);


// Auxiliary functions
InteractionFunction create_interaction_function(
  const std::string& interaction_name
);

InteractionFunctionGrad create_interaction_functionGrad(
    const std::string& interaction_name
);
