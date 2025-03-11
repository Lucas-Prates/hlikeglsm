#' Estimate LSM parameters
#'
#' @param n_iterations Number of iterations
#' @param n_samples Number of nodes
#' @param x Covariates in regression format (n * (n - 1) / 2, p) matrix
#' @param y Target in regression format (n * (n - 1) / 2) binary vector
#' @param node_indices_matrix Matrix indices provided by build_regression_data
#' @param initial_z Initial value of the latent variables Z
#' @param initial_gamma Initial value for gamma
#' @param initial_beta Initial value for beta
#' @param initial_intercept Initial value for the intercept
#' @param z_distribution List specifying the name and relevant information about
#' the distribution of the latent variable z
#' @param link Link function
#' @param similarity Similarity function
#' @param z_norm_threshold Threshold for the norm of latent variables z
#' @param max_step_norm Step size for the updates of z
#' @param n_initializations Number of initializations (used for printing)
#' @param current_initialization Current initialization (used for printing)
#'
#' @return Returns a list containing estimated values for the parameters and
#' for the latent variables
estimate_lsm = function(
  n_iterations,
  n_samples,
  x,
  y,
  node_indices_matrix,
  initial_z,
  initial_gamma,
  initial_beta,
  initial_intercept,
  z_distribution,
  link,
  similarity,
  z_norm_threshold,
  max_step_norm,
  n_initializations,
  current_initialization
) {

  dim_beta = length(initial_beta)
  similarity_function = create_similarity_function(similarity)
  ### convergences for checking model fitting
  convergence_beta = matrix(
    n_iterations * dim_beta,
    nrow = n_iterations,
    ncol = dim_beta
  )
  convergence_intercept = numeric(n_iterations)
  # TODO: remove or enhance this convergence gamma
  convergence_gamma = numeric(n_iterations)
  convergence_loglike = numeric(n_iterations)
  convergence_hlikelihood = numeric(n_iterations)
  convergence_z_loglike = numeric(n_samples * n_iterations)
  convergence_converged = logical(n_samples * n_iterations)
  convergence_update = logical(n_samples * n_iterations)
  update_ratio = numeric(n_samples)
  convergence_z_norm_diff = numeric(n_samples * n_iterations)
  loop_number = 1
  ###

  z = initial_z
  convergence_ratio = numeric(n_samples)

  gamma = initial_gamma
  beta = initial_beta
  intercept = initial_intercept

  for (iteration_number in 1:n_iterations) {
    ### estimate z
    node_order = sample(1:n_samples)
    for (node in node_order) {
      x_node = x[node_indices_matrix[node, ], ]
      y_node = y[node_indices_matrix[node, ]]
      updated_z_info = update_z_lsm(
        node = node,
        x_node = x_node,
        y_node = y_node,
        z = z,
        gamma = gamma,
        beta = beta,
        intercept = intercept,
        z_distribution = z_distribution,
        link = link,
        similarity = similarity
      )
      convergence_converged[loop_number] = updated_z_info$converged
      convergence_z_loglike[loop_number] = updated_z_info$loglike

      ### To avoid z going to inf because a node has no links
      ### we impose some restrictions
      new_z_node = updated_z_info$z_node
      norm_diff = norm(z[node, ] - new_z_node, "2")
      convergence_z_norm_diff[loop_number] = norm_diff
      delta_z = min(max_step_norm, norm_diff) * (
        (new_z_node - z[node, ]) / norm_diff
      )
      proposed_z_node = z[node, ] + delta_z

      z_loglike = updated_z_info$loglike
      if (updated_z_info$converged) {
        convergence_ratio[node] = convergence_ratio[node] + 1
        if (!is.na(z_loglike) && (z_loglike != Inf)) {
          if (!any(is.na(proposed_z_node))) {
            if (norm(proposed_z_node, "2") < z_norm_threshold) {
              convergence_update[loop_number] = TRUE
              update_ratio[node] = update_ratio[node] + 1
              z[node, ] = proposed_z_node
            }
          }
        }
      }
      ###
      loop_number = loop_number + 1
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
    ###

    ### estimate gamma
    updated_gamma_info = update_gamma_lsm(
      gamma,
      z_distribution,
      z
    )
    gamma = updated_gamma_info$gamma
    logdensity_z = compute_logdensity_z(z, z_distribution, gamma)
    convergence_gamma[iteration_number] = gamma$sd
    ###

    ### estimate beta
    z_regression_vector = build_z_regression_vector(
      n_samples,
      similarity_function,
      z
    )
    updated_beta_info = update_beta_lsm(
      x = x,
      y = y,
      z_regression_vector = z_regression_vector,
      initial_beta = beta,
      initial_intercept = intercept,
      link = link
    )

    beta = updated_beta_info$beta
    intercept = updated_beta_info$intercept
    loglike = updated_beta_info$loglike
    hlikelihood = loglike + logdensity_z
    glm_object = updated_beta_info$glm_object
    convergence_beta[iteration_number, ] = beta
    convergence_intercept[iteration_number] = intercept
    convergence_loglike[iteration_number] = updated_beta_info$loglike
    convergence_hlikelihood[iteration_number] = hlikelihood
    ###
  }
  convergence_ratio = convergence_ratio / iteration_number
  update_ratio = update_ratio / iteration_number

  lsm_info = list(
    intercept = intercept,
    beta = beta,
    z = z,
    gamma = gamma,
    loglike = loglike,
    hlikelihood = hlikelihood,
    glm_object = glm_object,
    convergence_ratio = convergence_ratio,
    update_ratio = update_ratio,
    convergence_gamma = convergence_gamma,
    convergence_beta = convergence_beta,
    convergence_intercept = convergence_intercept,
    convergence_loglike = convergence_loglike,
    convergence_converged = convergence_converged,
    convergence_update = convergence_update,
    convergence_z_norm_diff = convergence_z_norm_diff
  )
  return(lsm_info)
}
