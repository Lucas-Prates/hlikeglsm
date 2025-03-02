#' Creates a wrapper for the link function
#'
#' @param link Name of the link function.
#'
#' @return Link function to compute the probabilities of connections
#'
create_link_function = function(link) {
  switch(
    link,
    logit = {
      link_function = plogis
    },
    probit = {
      link_function = pnorm
    },
    stop("Invalid link function!")
  )
  return(link_function)
}
