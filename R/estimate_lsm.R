#' Estimate LSM parameters
#'
#' @param n_iterations Number of iterations
#' @param n_samples Number of nodes
#' @param X Covariates in regression format (n * (n - 1) / 2, p) matrix
#' @param Y Target in regression format (n * (n - 1) / 2) binary vector
#' @param node_indices_matrix Matrix indices provided by build_regression_data
#' @param initial_Z Initial value of the latent variables Z
#' @param initial_beta Initial value for beta
#' @param initial_intercept Initial value for the intercept
#' @param link Link function
#' @param similarity Similarity function
#' @param Z_norm_threshold Threshold for the norm of latent variables Z
#' @param max_step_norm Step size for the updates of Z
#' @param n_initializations Number of initializations (used for printing)
#' @param current_initialization Current initialization (used for printing)
#' @param verbose Remove me latter :)
#'
#' @return
estimate_lsm = function(
  n_iterations,
  n_samples,
  X,
  Y,
  node_indices_matrix,
  initial_Z,
  initial_beta,
  initial_intercept,
  link,
  similarity,
  Z_norm_threshold,
  max_step_norm,
  n_initializations,
  current_initialization,
  verbose
){

  dim_beta = length(initial_beta)
  ### traces for checking model fitting
  trace_beta = matrix(n_iterations * dim_beta, nrow = n_iterations, ncol = dim_beta)
  trace_intercept = numeric(n_iterations)
  trace_loglike = numeric(n_iterations)
  trace_Z_loglike = numeric(n_samples * n_iterations)
  trace_converged = logical(n_samples * n_iterations)
  trace_update = logical(n_samples * n_iterations)
  update_ratio = numeric(n_samples)
  trace_Z_norm_diff = numeric(n_samples * n_iterations)
  ###

  Z = initial_Z
  convergence_ratio = numeric(n_samples)
  s = 1

  beta = initial_beta
  intercept = initial_intercept

  for(iteration_number in 1:n_iterations){
    node_order = sample(1:n_samples)
    for(node in node_order){
      X_node = X[node_indices_matrix[node, ], ]
      Y_node = Y[node_indices_matrix[node, ]]
      if(dim_beta > 1){
        X_offset = X_node %*% beta + intercept
      }
      else{
        X_offset = X_node * beta + intercept
      }
      update_Z_info = update_Z_lsm(
        node = node,
        X_offset = X_offset,
        Y_node = Y_node,
        Z_without_node = Z[-node, ],
        Z_node_start = Z[node, ],
        link,
        similarity
      )
      trace_converged[s] = update_Z_info$converged
      trace_Z_loglike[s] = update_Z_info$loglike

      new_Z_node = update_Z_info$Z_node
      norm_diff = norm(Z[node, ] - new_Z_node, "2")
      trace_Z_norm_diff[s] = norm_diff
      proposed_Z_node = Z[node, ] + min(max_step_norm, norm_diff) * ((new_Z_node - Z[node, ]) / norm_diff)


      Z_loglike = update_Z_info$loglike
      if(update_Z_info$converged){
        convergence_ratio[node] = convergence_ratio[node] + 1
        if(!is.na(Z_loglike) && (Z_loglike != Inf)){
          if(!any(is.na(proposed_Z_node))){
            if(norm(proposed_Z_node, "2") < Z_norm_threshold){
              trace_update[s] = TRUE
              update_ratio[node] = update_ratio[node] + 1
              Z[node, ] = proposed_Z_node
            }
          }
        }
      }
      s = s + 1
      if(verbose){
        cat("\r", rep(" ", 80)) # flush line
        cat(paste0("\rTotal progress = ", round(100 * ((current_initialization - 1) * n_iterations + iteration_number) / (n_initializations * n_iterations)), "%"))
        cat(paste0(" | Iteration progress = ", round(100 *  iteration_number / n_iterations ), "%"))
      }
    }

    Z_regression_vector = build_Z_regression_vector(n_samples, similarity, Z)
    update_beta_info = update_beta_lsm(
      X = X,
      Y = Y,
      Z_regression_vector = Z_regression_vector,
      initial_beta = beta,
      initial_intercept = intercept,
      link = link
    )

    beta = update_beta_info$beta
    intercept = update_beta_info$intercept
    loglike = update_beta_info$loglike
    glm_object = update_beta_info$glm_object
    trace_beta[iteration_number, ] = beta
    trace_intercept[iteration_number] = intercept
    trace_loglike[iteration_number] = update_beta_info$loglike
  }
  convergence_ratio = convergence_ratio / iteration_number
  update_ratio = update_ratio / iteration_number

  lsm_info = list(
    intercept = intercept,
    beta = beta,
    Z = Z,
    loglike = loglike,
    glm_object = glm_object,
    convergence_ratio = convergence_ratio,
    update_ratio = update_ratio,
    trace_beta = trace_beta,
    trace_intercept = trace_intercept,
    trace_loglike = trace_loglike,
    trace_converged = trace_converged,
    trace_update = trace_update,
    trace_Z_norm_diff = trace_Z_norm_diff
  )
  return(lsm_info)
}

