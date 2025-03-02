#' Estimate LSM parameters
#'
#' @param n_iterations Number of iterations
#' @param n_samples Number of nodes
#' @param x Covariates in regression format (n * (n - 1) / 2, p) matrix
#' @param y Target in regression format (n * (n - 1) / 2) binary vector
#' @param node_indices_matrix Matrix indices provided by build_regression_data
#' @param initial_z Initial value of the latent variables Z
#' @param initial_beta Initial value for beta
#' @param initial_intercept Initial value for the intercept
#' @param link Link function
#' @param similarity Similarity function
#' @param z_norm_threshold Threshold for the norm of latent variables z
#' @param max_step_norm Step size for the updates of z
#' @param n_initializations Number of initializations (used for printing)
#' @param current_initialization Current initialization (used for printing)
#' @param verbose Remove me latter :)
#'
#' @return
estimate_lsm = function(
  n_iterations,
  n_samples,
  x,
  y,
  node_indices_matrix,
  initial_z,
  initial_beta,
  initial_intercept,
  link,
  similarity,
  z_norm_threshold,
  max_step_norm,
  n_initializations,
  current_initialization,
  verbose
) {

  dim_beta = length(initial_beta)
  ### traces for checking model fitting
  trace_beta = matrix(
    n_iterations * dim_beta,
    nrow = n_iterations,
    ncol = dim_beta
  )
  trace_intercept = numeric(n_iterations)
  trace_loglike = numeric(n_iterations)
  trace_z_loglike = numeric(n_samples * n_iterations)
  trace_converged = logical(n_samples * n_iterations)
  trace_update = logical(n_samples * n_iterations)
  update_ratio = numeric(n_samples)
  trace_z_norm_diff = numeric(n_samples * n_iterations)
  ###

  z = initial_z
  convergence_ratio = numeric(n_samples)
  s = 1

  beta = initial_beta
  intercept = initial_intercept

  for (iteration_number in 1:n_iterations) {
    node_order = sample(1:n_samples)
    for (node in node_order) {
      x_node = x[node_indices_matrix[node, ], ]
      y_node = y[node_indices_matrix[node, ]]
      if (dim_beta > 1) {
        x_offset = x_node %*% beta + intercept
      } else {
        x_offset = x_node * beta + intercept
      }
      update_z_info = update_z_lsm(
        node = node,
        x_offset = x_offset,
        y_node = y_node,
        z_without_node = z[-node, ],
        z_node_start = z[node, ],
        link,
        similarity
      )
      trace_converged[s] = update_z_info$converged
      trace_z_loglike[s] = update_z_info$loglike

      new_z_node = update_z_info$z_node
      norm_diff = norm(z[node, ] - new_z_node, "2")
      trace_z_norm_diff[s] = norm_diff
      delta_z = min(max_step_norm, norm_diff) * (
        (new_z_node - z[node, ]) / norm_diff
      )
      proposed_z_node = z[node, ] + delta_z


      z_loglike = update_z_info$loglike
      if (update_z_info$converged) {
        convergence_ratio[node] = convergence_ratio[node] + 1
        if (!is.na(z_loglike) && (z_loglike != Inf)) {
          if (!any(is.na(proposed_z_node))) {
            if (norm(proposed_z_node, "2") < z_norm_threshold) {
              trace_update[s] = TRUE
              update_ratio[node] = update_ratio[node] + 1
              z[node, ] = proposed_z_node
            }
          }
        }
      }
      s = s + 1
      if (verbose) {
        cat("\r", rep(" ", 80)) # flush line
        total_iterations = n_initializations * n_iterations
        total_progress = (current_initialization - 1) * n_iterations
        total_progress = total_progress + iteration_number
        total_progress = total_progress / total_iterations
        total_progress = round(100 * total_progress)
        cat(paste0("\rTotal progress = ", total_progress, "%"))
        iteration_progress = round(100 *  iteration_number / n_iterations)
        cat(paste0(" | Iteration progress = ", iteration_progress, "%"))
      }
    }

    z_regression_vector = build_z_regression_vector(n_samples, similarity, z)
    update_beta_info = update_beta_lsm(
      x = x,
      y = y,
      z_regression_vector = z_regression_vector,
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
    z = z,
    loglike = loglike,
    glm_object = glm_object,
    convergence_ratio = convergence_ratio,
    update_ratio = update_ratio,
    trace_beta = trace_beta,
    trace_intercept = trace_intercept,
    trace_loglike = trace_loglike,
    trace_converged = trace_converged,
    trace_update = trace_update,
    trace_z_norm_diff = trace_z_norm_diff
  )
  return(lsm_info)
}
