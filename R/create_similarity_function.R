#' Creates a wrapper for the similarity function
#'
#' @param similarity Name of the similarity function
#'
#' @return similarity function to compute the similarity of latent variables
#'
create_similarity_function = function(similarity) {
  switch(
    similarity,
    dotproduct = {
      similarity_function = function(zi, zj) {return(zi %*% zj)}
    },
    norm = {
      similarity_function = function(zi, zj) {return(- norm(zi - zj, "2"))}
    },
    stop("Invalid similarity function! Available functions are
         ('dotproduct', 'norm') ")
  )
  return(similarity_function)
}
