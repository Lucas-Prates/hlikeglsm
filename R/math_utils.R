# Auxiliary function to avoid computational problems
truncate_prob = function(prob) {
  threshold = 1e-7
  return(max(min(prob, 1 - threshold), threshold))
}


# TODO: remove this if it is unnecessary
##' Computes the inverse of a DBC (double-block-constant) matrix
##'
##' @param n First dimension of the DBC matrix
##' @param A symmetric matrix in the block-diagonal
##' @param B Symmetric matrix outside the block-diagonal
##'
##' @returns The inverse of the DBC formed by A and B
##' @export
##'
##' @examples
#compute_dbc_inverse = function(n, A, B){
#  inverse_term = solve(A + ((n - 1) * B)) %*% B %*% solve(A - B)
#  dbc_inverse = kronecker(diag(n), solve(A - B))
#  dbc_inverse = dbc_inverse - kronecker(matrix(1, nrow = n, ncol = n), inverse_term)
#  return(dbc_inverse)
#}
#
#compute_dbc_inverse_ritter = function(n, A, B){
#  inv1 = solve(A + ((n - 1) * B))
#  inv2 = solve(A - B)
#  V = (1 / n) * (inv1 + ((n - 1) * inv2) )
#  U = (1 / n) * (inv1 - inv2)
#  dbc_inverse = create_dbc(n, V, U)
#  return(dbc_inverse)
#}
#
#create_dbc = function(n, A, B){
#  dbc = kronecker(diag(n), A - B)
#  dbc = dbc + kronecker(matrix(1, nrow = n, ncol = n), B)
#  return(dbc)
#}
