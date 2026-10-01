#' Estimate glsm parameters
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
#' @param y_distribution Name of the distribution of Y
#' @param link Link function
#' @param interaction String containing the name of the interaction function
#' @param z_norm_threshold Threshold for the norm of latent variables z
#' @param max_step_norm Step size for the updates of z
#' @param n_initializations Number of initializations (used for printing)
#' @param current_initialization Current initialization (used for printing)
#' @param initil_y_sd Initial value for the estimated variance of Y|X,Z when
#' Y has normal distribution
#'
#' @return Returns a list containing estimated values for the parameters and
#' for the latent variables
estimate_glsm = function(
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
  y_distribution,
  link,
  interaction,
  z_norm_threshold,
  max_step_norm,
  n_initializations,
  current_initialization,
  initial_y_sd,
  verbose
) {

  dim_beta = length(initial_beta)
  ###

  z = initial_z

  gamma = initial_gamma
  beta = initial_beta
  intercept = initial_intercept
  hlikelihood = initial_hlikelihood
  hlikelihood_per_iteration = numeric(max_iterations)
  stop_condition = NULL
  y_sd = initial_y_sd

  for (iteration_number in 1:max_iterations) {
    ### estimate z
    node_order = sample(1:n_samples)
    for (node in node_order) {
      old_node_z = z[node, ]
      x_node = x[node_indices_matrix[node, ], ]
      y_node = y[node_indices_matrix[node, ]]
      updated_z_info = update_z_glsm(
        node = node,
        x_node = x_node,
        y_node = y_node,
        z = z,
        gamma = gamma,
        beta = beta,
        intercept = intercept,
        y_distribution = y_distribution,
        z_norm_threshold,
        link = link,
        interaction = interaction,
        y_sd = y_sd
      )

      ### To avoid z going to inf because a node has no links
      ### we impose some restrictions
      new_z_node = updated_z_info$z_node
      #if (interaction == "euclidean") {
      #  z[node, ] = new_z_node
      #}

      # this is done because the euclidean optimization replaces the old value
      z[node, ] = old_node_z
      norm_diff = norm(z[node, ] - new_z_node, "2")
      MINIMUM_STEP_SIZE = 1e-4
      if (norm_diff > MINIMUM_STEP_SIZE) {
        delta_z = min(max_step_norm, norm_diff) * (
          (new_z_node - z[node, ]) / norm_diff
        )
        proposed_z_node = z[node, ] + delta_z
        z_loglike = updated_z_info$loglike
        if (updated_z_info$converged) {
          if (!is.na(z_loglike) && (z_loglike != Inf)) {
            if (!any(is.na(proposed_z_node))) {
              if (norm(proposed_z_node, "2") < z_norm_threshold) {
                z[node, ] = proposed_z_node
                if (iteration_number > 1) {
                  update_vectorized_z(
                    z_regression_vector,
                    z,
                    node,
                    n_samples,
                    interaction
                  )
                }
              }
            }
          }
        }
      }
    }
    ###

    ### estimate gamma
    gamma = update_gamma_glsm(
      interaction,
      z
    )
    logdensity_z = compute_logdensity_z(interaction, z, gamma)
    ###

    if (iteration_number == 1) {
      z_regression_vector = vectorize_z(
        n_samples,
        interaction,
        z
      )
    }

    ### estimate beta
    updated_beta_info = update_beta_glsm(
      x = x,
      y = y,
      y_distribution = y_distribution,
      z_regression_vector = z_regression_vector,
      initial_beta = beta,
      initial_intercept = intercept,
      link = link
    )
    last_beta = beta
    beta = updated_beta_info$beta
    intercept = updated_beta_info$intercept
    # intercept / z mean correction
    dim_latent = ncol(z)
    if ((interaction == "nre_inner_product") || (interaction == "nre_euclidean")) {
      mean_nre = mean(z[, 1])
      mean_z = apply(z[, 2:dim_latent], 2, mean)
      z[, 1] = z[, 1] - mean_nre
      z[, 2:dim_latent] = z[, 2:dim_latent] - rep(mean_z, each = n_samples)
      if (interaction == "nre_inner_product") {
        intercept = intercept + (2 * mean_nre) + (mean_z %*% mean_z)
      }
      if (interaction == "nre_euclidean") {
        intercept = intercept + (2 * mean_nre)
      }
    } else if (interaction == "nre") {
      mean_nre = mean(z)
      z = z - mean_nre
      intercept = intercept + (2 * mean_nre)
    } else {
      mean_z = apply(z, 2, mean)
      z = z - rep(mean_z, n_samples)
      if (interaction == "inner_product") {
        intercept = intercept + (mean_z %*% mean_z)
      }
    }
    loglike = updated_beta_info$loglike
    last_hlikelihood = hlikelihood
    hlikelihood = loglike + logdensity_z
    hlikelihood_per_iteration[iteration_number] = as.numeric(hlikelihood)
    if (y_distribution == "normal") {
      y_sd = updated_beta_info$y_sd
    }
    ###

    ### Check early stop conditions
    beta_norm_diff = norm(beta - last_beta, "2") / norm(beta, "2")
    hlike_norm_diff = abs(hlikelihood - last_hlikelihood) / abs(hlikelihood)

    if (is.na(hlike_norm_diff)) {
      hlikelihood = last_hlikelihood
      beta = last_beta
      stop_condition = "NaN hlikelihood update"
      break
    }

    if (is.na(beta_norm_diff)) {
      hlikelihood = last_hlikelihood
      beta = last_beta
      stop_condition = "NaN beta update"
      break
    }

    if (hlike_norm_diff < tolerance) {
      stop_condition = "hlikelihood tolerance reached"
      break
    }

    if (beta_norm_diff < tolerance) {
      stop_condition = "Beta tolerance reached"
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
  if (iteration_number < max_iterations) {
    hlikelihood_per_iteration[iteration_number:max_iterations] = as.numeric(hlikelihood)
  }
  if ((iteration_number == max_iterations) && (is.null(stop_condition))) {
    stop_condition = "Maximum iterations reached"
  }

  lsm_info = list(
    intercept = intercept,
    beta = beta,
    z = z,
    gamma = gamma,
    hlikelihood = as.numeric(hlikelihood),
    hlikelihood_per_iteration = hlikelihood_per_iteration,
    final_iteration_number = iteration_number,
    stop_condition = stop_condition
  )
  if (y_distribution == "normal") {
    lsm_info$y_sd = y_sd
  }
  return(lsm_info)
}
