#' Creates a wrapper for the kernel function
#'
#' @param kernel Name of the kernel function
#'
#' @return Kernel function to compute the similarity of latent variables
#'
create_kernel_function = function(kernel){
  switch(kernel,
    dotproduct = function(zi, zj){return(zi %*% zj)},
    norm = function(zi, zj){return(norm(zi - zj, "2"))},
    stop("Invalid kernel function!")
  )
}
