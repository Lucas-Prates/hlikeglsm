#' Estimate glsm parameters
#'
#' @param max_iterations Number of iterations
#' @param tolerance Tolerance for an early stop for the optimization algorithm
#' @param n_samples Number of nodes
#' @param x Covariates in regression format (n * (n - 1) / 2, p) matrix
#' @param y Target in regression format (n * (n - 1) / 2) binary vector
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
  X,
  y,
  dim_latent,
  y_distribution,
  interaction,
  link,
  control,
  verbose
) {

  dim_beta = dim(X)[3]
  n_samples = nrow(y)

  vectorized_data = vectorize_xy(
    n_samples,
    X,
    y
  )

  for (initialization_number in 1:control$n_initializations) {
    # hlikelihood of the best model
    best_hlikelihood = -Inf

    # skips multiple initializations when z is given
    if ((control$z_initialization == "random") || (initialization_number == 1)) {
      initialization_data = initialize_glsm(
        vectorized_data = vectorized_data,
        n_samples = n_samples,
        dim_latent = dim_latent,
        y_distribution = y_distribution,
        link = link,
        interaction = interaction,
        control = control
      )
    }
    z = initialization_data$z
    gamma = initialization_data$gamma
    beta = initialization_data$beta
    intercept = initialization_data$intercept
    hlikelihood = initialization_data$hlikelihood
    hlikelihood_per_iteration = numeric(control$max_iterations)
    stop_condition = NULL
    y_sd = initialization_data$y_sd

    for (iteration_number in 1:control$max_iterations) {
      ### estimate z
      node_order = sample(1:n_samples)
      for (node in node_order) {
        old_node_z = z[node, ]
        x_node = vectorized_data$x[vectorized_data$node_indices_matrix[node, ], ]
        y_node = vectorized_data$y[vectorized_data$node_indices_matrix[node, ]]
        updated_z_info = update_z_glsm(
          node = node,
          x_node = x_node,
          y_node = y_node,
          z = z,
          gamma = gamma,
          beta = beta,
          intercept = intercept,
          y_distribution = y_distribution,
          control,
          link = link,
          interaction = interaction,
          y_sd = y_sd
        )

        ### To avoid z going to inf because a node has no links
        ### we impose some restrictions
        update_flag = updated_z_info$update_flag
        if (update_flag) {
          z[node, ] = updated_z_info$z_node
        }
        # iteration number needs to be greater than one because we do not
        # construct z_regression_vector here, only update it!
        if ((update_flag) && (iteration_number > 1)) {
          update_vectorized_z(
            z_regression_vector,
            z,
            node,
            n_samples,
            interaction
          )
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
        vectorized_data,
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

      if (hlike_norm_diff < control$tolerance) {
        stop_condition = "hlikelihood tolerance reached"
        break
      }

      if (beta_norm_diff < control$tolerance) {
        stop_condition = "Beta tolerance reached"
        break
      }

      ###


      ### Print progress
      if (verbose) {
        cat("\r", rep(" ", 80)) # flush line
        total_iterations = control$n_initializations * control$max_iterations
        total_progress = (initialization_number - 1) * control$max_iterations
        total_progress = total_progress + iteration_number
        total_progress = total_progress / total_iterations
        total_progress = round(100 * total_progress)
        cat(paste0("\rTotal progress = ", total_progress, "%"))
        iteration_progress = round(100 *  iteration_number / control$max_iterations)
        cat(paste0(" | Iteration progress = ", iteration_progress, "%"))
      }
      ###
    }
    if (iteration_number < control$max_iterations) {
      hlikelihood_per_iteration[iteration_number:control$max_iterations] = as.numeric(hlikelihood)
    }
    if ((iteration_number == control$max_iterations) && (is.null(stop_condition))) {
      stop_condition = "Maximum iterations reached"
    }

    if (best_hlikelihood < hlikelihood) {
      glsm_info = list(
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
        glsm_info$y_sd = y_sd
      }
    }
  }

  if (verbose) {
    cat("\r", rep(" ", 80)) # flush line
    cat("\rGLSM parameters fitting finished!")
    cat("\rGLSM Computing variance-covariance matrix...")
  }

  # Compute variance-covariance matrix
  y_sd = 0
  if (y_distribution == "normal") {
    y_sd = glsm_object$y_sd
  }

  glsm_info$beta_var = compute_beta_var(
    x = X,
    z = glsm_info$z,
    intercept = glsm_info$intercept,
    beta = glsm_info$beta,
    gamma = glsm_info$gamma,
    y_distribution = y_distribution,
    interaction = interaction,
    y_sd = y_sd
  )

  return(glsm_info)
}
