#' Diagnostics plots for a fitted glsm object
#'
#' @param x An object of the 'glsm' class. We use x as the variable signature
#' due to R argument matching
#' @param y The edges target matrix used to fit the model
#' @param X The edges covariates tensor used to fit the model
#' @param what Name of the diagnostic plots to be shown. There are three valid
#' values: "QQ-residuals", which show the QQ-plot of the quantile residuals vs
#' normal theoretical quantiles, "fitted", which shows the residuals vs fitted
#' values, and "all", which show both. Default is "all"
#' @param confidence_band Boolean indicating if Monte Carlo bands should be
#' constructed for the QQ-residuals plot. Not used if only "fitted" is chosen
#' @param confidence_level Confidence level of the Monte Carlo Bands
#' @param number_of_repetitions Number of Monte Carlo repetitions
#' @param density A flag indicating if the Residuals x Fitted plot should show
#' a heat-map of the points distribution to ease visualization. Default value is
#' NULL, in which case density is FALSE when the number of nodes is smaller
#' than 200 and TRUE otherwise
#' @param verbose A flag indicating if progress should be printed
#'
#' @export
plot.glsm = function(
  x, # this is the glsm object. We use x as the variable signature due to R argument matching
  y,
  X,
  what = "all",
  confidence_band = FALSE,
  confidence_level = 0.95,
  number_of_repetitions = 100,
  density = NULL,
  verbose = TRUE
) {


  n_nodes = x$metadata$n_nodes
  n_pairs = (n_nodes * (n_nodes - 1)) / 2

  augmented_X = augment_X(X, x$metadata$intercept, n_nodes)

  # save user settings
  user_mfrow = par()$mfrow
  if (what != "all") {
    par(mfrow = c(1, 1))
  } else {
    par(mfrow = c(1, 2))
  }
  if (confidence_band) {
    confidence_band_info = create_confidence_band(
      x,
      augmented_X,
      confidence_level,
      number_of_repetitions,
      verbose = verbose
    )
  }
  vectorized_data = vectorize_y(n_nodes, y);
  fitted_values = fitted_glsm_vectorized(
    augmented_X,
    x$z,
    x$metadata$y_distribution,
    x$metadata$interaction,
    n_nodes,
    x$coefficients
  )
  quantile_residuals = get_quantile_residuals(x, fitted_values, vectorized_data$vectorized_y)
  finite_flag = is.finite(quantile_residuals)
  quantile_residuals = quantile_residuals[finite_flag]
  n_infinite = n_pairs - sum(finite_flag)
  if (n_infinite > 0) {
    message = paste0(
      "Dropped ", n_infinite,
      " edge observations from the Y-qqplot ",
      "because their quantile residual was infinite."
    )
    warning(message)
  }

  if ((what == "all") || (what == "QQ-residuals")) {
    qqnorm(
      quantile_residuals,
      main = "Q-Q Plot Quantile Residuals",
      cex = 0.5
    )
    qqline(quantile_residuals, col = "red")
    if (confidence_band) {
      theoretical_quantiles = qnorm(ppoints(n_pairs))
      lines(
        theoretical_quantiles,
        confidence_band_info$residuals_lower_quantiles,
        lwd = 2, col = "blue")
      lines(
        theoretical_quantiles,
        confidence_band_info$residuals_upper_quantiles,
        lwd = 2, col = "blue")
    }
  }
  if ((what == "all") || (what == "fitted")) {
    density_flag = density
    if (is.null(density_flag)) {density_flag = FALSE} # avoids NULL logical comparison
    if ((density_flag) || ((is.null(density) && (n_nodes >= 200)))) {
      smooth_palette = hcl.colors(30, palette = "Viridis")
      smoothScatter(
        fitted_values[finite_flag],
        quantile_residuals,
        colramp = colorRampPalette(smooth_palette),
        main = "Quantile Residuals x Fitted Values",
        xlab = "Fitted Values",
        ylab = "Residuals",
      )
      abline(h = 0, col = "red", lty = "dashed")
    }
    else {
      plot(fitted_values[finite_flag],
           quantile_residuals,
           main = "Quantile Residuals x Fitted Values",
           xlab = "Fitted Values",
           ylab = "Residuals",
           cex = 0.5
           )
      abline(h = 0, col = "red", lty = "dashed")
    }
  }
  # set user settings
  on.exit({par(mfrow = user_mfrow)})
}

#' Auxiliary function that computes the quantile residuals
get_quantile_residuals = function(
  glsm_obj,
  fitted_values,
  vectorized_y
) {
  n_nodes = glsm_obj$metadata$n_nodes
  n_pairs = length(fitted_values)
  if (glsm_obj$metadata$y_distribution == "normal") {
    quantile_residuals = (vectorized_y - fitted_values) / glsm_obj$y_sd
  }
  if (glsm_obj$metadata$y_distribution == "bernoulli") {
    lower_limit = pbinom(vectorized_y - 1, prob = fitted_values, size = 1)
    upper_limit = pbinom(vectorized_y, prob = fitted_values, size = 1)
    quantile_residuals = runif(n_pairs, lower_limit, upper_limit)
    quantile_residuals = qnorm(quantile_residuals)
  }
  if (glsm_obj$metadata$y_distribution == "poisson") {
    lower_limit = ppois(vectorized_y - 1, fitted_values)
    upper_limit = ppois(vectorized_y, fitted_values)
    quantile_residuals = runif(n_pairs, lower_limit, upper_limit)
    quantile_residuals = qnorm(quantile_residuals)
  }
  return(quantile_residuals)
}


#' Generates Monte Carlo confidence bands
create_confidence_band = function(
  glsm_obj,
  augmented_X,
  confidence_level,
  number_of_repetitions,
  verbose
) {
  n_nodes = glsm_obj$metadata$n_nodes
  quantiles_matrix = matrix(NA, nrow = number_of_repetitions, ncol = (n_nodes * (n_nodes - 1)) / 2 )

  for(rep_number in 1:number_of_repetitions) {
    if (verbose) {
      cat(paste0("\r", strrep(" ", 100)))
      cat(paste0(
        "\r Generating confidence bands. Progress: ",
        round(100 * (rep_number - 1) / number_of_repetitions, 2),
        "%")
      )
    }
    ran_succesfully = FALSE
    while (!ran_succesfully) {
      try(
        {
          ###
          sim_data = rglsm(
            n_nodes = n_nodes,
            intercept = FALSE, # since X is already augmented, we have the intercept if it is there
            random_effects = glsm_obj$metadata$random_effects,
            coefficients = glsm_obj$coefficients,
            y_distribution = glsm_obj$metadata$y_distribution,
            similarity = glsm_obj$metadata$similarity,
            dim_similarity = glsm_obj$metadata$dim_similarity,
            z = glsm_obj$z,
            X = augmented_X
          )
          sim_glsm = glsm(
            y = sim_data$y,
            X = augmented_X,
            intercept = FALSE, # since X is already augmented, we have the intercept if it is there
            random_effects = glsm_obj$metadata$random_effects,
            y_distribution = glsm_obj$metadata$y_distribution,
            similarity = glsm_obj$metadata$similarity,
            dim_similarity = glsm_obj$metadata$dim_similarity,
            control = glsm_obj$metadata$control,
            verbose = F
          )
          ran_succesfully = TRUE
        },
        # silent = TRUE
      )
    }
    # quantiles for residuals
    sim_data_vectorized_data = vectorize_y(n_nodes, sim_data$y)
    fitted_values_sim = fitted_glsm_vectorized(
      augmented_X,
      sim_glsm$z,
      sim_glsm$metadata$y_distribution,
      sim_glsm$metadata$interaction,
      sim_glsm$metadata$n_nodes,
      sim_glsm$coefficients
    )
    quantile_residuals = get_quantile_residuals(sim_glsm, fitted_values_sim, sim_data_vectorized_data$vectorized_y)
    quantiles_matrix[rep_number, ] = sort(quantile_residuals)
  }
  get_lower_quantile = function(X) {quantile(X, (1 - confidence_level) / 2 )}
  get_upper_quantile = function(X) {quantile(X, (1 + confidence_level) / 2 )}
  lower_quantiles = apply(quantiles_matrix, 2, get_lower_quantile)
  upper_quantiles = apply(quantiles_matrix, 2, get_upper_quantile)
  confidence_band_info = list (
    residuals_lower_quantiles = lower_quantiles,
    residuals_upper_quantiles = upper_quantiles
  )
  if (verbose) {
    cat(paste0("\r", strrep(" ", 100)))
    cat("\r Finished generating confidence bands!")
  }

  return(confidence_band_info)
}
