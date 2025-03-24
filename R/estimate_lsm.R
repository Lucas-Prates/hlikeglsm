#' Estimate LSM parameters
#'
#' @param max_iterations Number of iterations
#' @param tolerance Tolerance for an early stop for the optimization algorithm
#' @param n_samples Number of nodes
#' @param x Covariates in regression format (n * (n - 1) / 2, p) matrix
#' @param y Target in regression format (n * (n - 1) / 2) binary vector
#' @param node_indices_matrix Matrix indices provided by build_regression_data
#' @param initial_z Initial value of the latent variables Z
#' @param initial_gamma Initial value for gamma
#' @param initial_beta Initial value for beta
#' @param initial_intercept Initial value for the intercept
#' @param initial_hlikelihood Initial value for the h-likelihood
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
  max_iterations,
  tolerance,
  n_samples,
  x,
  y,
  node_indices_matrix,
  initial_z,
  initial_gamma,
  initial_beta,
  initial_intercept,
  initial_hlikelihood,
  z_distribution,
  link,
  similarity,
  z_norm_threshold,
  max_step_norm,
  n_initializations,
  current_initialization,
  verbose
) {

  # TODO: implement the early stopping
  dim_beta = length(initial_beta)
  similarity_function = create_similarity_function(similarity)
  ### convergences for checking model fitting
  convergence_beta = matrix(
    max_iterations * dim_beta,
    nrow = max_iterations,
    ncol = dim_beta
  )
  convergence_intercept = numeric(max_iterations)
  # TODO: remove or enhance this convergence gamma
  convergence_gamma = numeric(max_iterations)
  convergence_loglike = numeric(max_iterations)
  convergence_hlikelihood = numeric(max_iterations)
  convergence_z_loglike = numeric(n_samples * max_iterations)
  convergence_converged = logical(n_samples * max_iterations)
  convergence_update = logical(n_samples * max_iterations)
  update_ratio = numeric(n_samples)
  convergence_z_norm_diff = numeric(n_samples * max_iterations)
  loop_number = 1
  ###

  z = initial_z
  convergence_ratio = numeric(n_samples)

  gamma = initial_gamma
  beta = initial_beta
  intercept = initial_intercept
  hlikelihood = initial_hlikelihood

  for (iteration_number in 1:max_iterations) {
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
        z_norm_threshold,
        link = link,
        similarity = similarity
      )
      convergence_converged[loop_number] = updated_z_info$converged
      convergence_z_loglike[loop_number] = updated_z_info$loglike

      ### To avoid z going to inf because a node has no links
      ### we impose some restrictions
      new_z_node = updated_z_info$z_node
      if (similarity == "euclidian_norm") {
        z[node, ] = new_z_node
      }
      if (similarity == "inner_product") {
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
      }
      ###
      loop_number = loop_number + 1
    }
    ###

    ### estimate gamma
    updated_gamma_info = update_gamma_lsm(
      gamma,
      z_distribution,
      z
    )
    last_gamma = gamma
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
    last_beta = beta
    beta = updated_beta_info$beta
    intercept = updated_beta_info$intercept
    loglike = updated_beta_info$loglike
    last_hlikelihood = hlikelihood
    hlikelihood = loglike + logdensity_z
    glm_object = updated_beta_info$glm_object
    convergence_beta[iteration_number, ] = beta
    convergence_intercept[iteration_number] = intercept
    convergence_loglike[iteration_number] = updated_beta_info$loglike
    convergence_hlikelihood[iteration_number] = hlikelihood
    ###

    ### Check early stop conditions
    beta_norm_diff = norm(beta - last_beta, "2") / norm(beta, "2")
    if (z_distribution$name == "spherical_normal") {
      gamma_norm_diff = norm(gamma$sd - last_gamma$sd, "2") /
        norm(last_gamma$sd, "2")
    }
    hlike_norm_diff = abs(hlikelihood - last_hlikelihood) /
      abs(hlikelihood)
    if (
      (hlike_norm_diff < tolerance) || (
        (beta_norm_diff < tolerance) && (gamma_norm_diff < tolerance)
      )
    ) {
      if (iteration_number != max_iterations){
        convergence_hlikelihood[(iteration_number + 1):max_iterations] =
          convergence_hlikelihood[iteration_number]
        convergence_gamma[(iteration_number + 1):max_iterations] =
          convergence_gamma[iteration_number]
        convergence_intercept[(iteration_number + 1):max_iterations] =
          convergence_intercept[iteration_number]
        for (i in 1:dim_beta) {
          convergence_beta[(iteration_number + 1):max_iterations, i] =
            convergence_beta[iteration_number, i]
        }
      }
      break
    }

    ###


    ### Print progress
    if (verbose) {
      cat("\r", rep(" ", 80)) # flush line
      total_iterations = n_initializations * max_iterations
      total_progress = (current_initialization - 1) * max_iterations
      total_progress = total_progress + iteration_number
      total_progress = total_progress / total_iterations
      total_progress = round(100 * total_progress)
      cat(paste0("\rTotal progress = ", total_progress, "%"))
      iteration_progress = round(100 *  iteration_number / max_iterations)
      cat(paste0(" | Iteration progress = ", iteration_progress, "%"))
    }
    ###
  }
  convergence_ratio = convergence_ratio / iteration_number
  update_ratio = update_ratio / iteration_number

  # TODO: remove loglike
  # TODO: remove convergence vectors (except for the hlikelihood)
  lsm_info = list(
    intercept = intercept,
    beta = beta,
    z = z,
    gamma = gamma,
    loglike = as.numeric(loglike),
    hlikelihood = as.numeric(hlikelihood),
    glm_object = glm_object,
    convergence_ratio = convergence_ratio,
    update_ratio = update_ratio,
    convergence_gamma = convergence_gamma,
    convergence_beta = convergence_beta,
    convergence_intercept = convergence_intercept,
    convergence_loglike = convergence_loglike,
    convergence_converged = convergence_converged,
    convergence_hlikelihood = convergence_hlikelihood,
    convergence_update = convergence_update,
    convergence_z_norm_diff = convergence_z_norm_diff
  )
  return(lsm_info)
}
