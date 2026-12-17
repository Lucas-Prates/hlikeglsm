#' Lazega Lawyers Network for GLSM
#'
#' A preprocessed version of the Lazega lawyers network
#' dataset, prepared for fitting generalized latent
#' space models. A detailed description can be found in the sand package.
#'
#' @format A list containing three attributes:
#' \describe{
#'   \item{graph}{An undirected igraph object representing
#'   the Lazega lawyers network}
#'   \item{y}{The adjacency matrix of the network}
#'   \item{X}{An array of edge covariates of dimension 36 x 36 x 6. The edge
#'   covariates are: (X1) Absolute difference in years of experience;
#'   (X2) Absolute difference between ages; (X3) Same Gender;
#'   (X4) Same Law Practice; (X5) Same Office; (X6) Same Law School graduation
#'   }
#' }
#'
#' @details
#' The dataset is derived from the Lazega lawyers network
#' distributed in the sand package
#'
#' @references
#' Lazega, E. (2001).
#' The Collegial Phenomenon: The Social Mechanisms of
#' Cooperation Among Peers in a Corporate Law Partnership.
#' Oxford University Press
#'
#' @source
#' Original network data provided by Emmanuel Lazega
#' to the authors of the sand package
#'
"lazega_glsm"
