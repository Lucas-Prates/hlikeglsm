#' TODO: DOCUMENT THIS FUNCTION
#' @export
diagnostics_glsm = function(
  glsm_obj,
  x,
  y,
  what = "all",
  confidence_band = FALSE,
  confidence_level = 0.95,
  number_of_repetitions = 20,
  density = NULL,
  main = "CHANGEMEBACK :)"
) {
  n_samples = glsm_obj$metadata$n_samples
  n_pairs = (n_samples * (n_samples - 1)) / 2
  # save user settings
  user_mfrow = par()$mfrow
  if (what != "all") {
    # TODO: CHANGEMEBACKTOO
    # par(mfrow = c(1, 1))
  } else {
    par(mfrow = c(1, 2))
  }
  if (confidence_band) {
    confidence_band_info = create_confidence_band(
      glsm_obj,
      x,
      confidence_level,
      number_of_repetitions
    )
  }
  vectorized_data = vectorize_y(n_samples, y);
  fitted_values = fitted_glsm_vectorized(
    x,
    glsm_obj$z,
    glsm_obj$metadata$y_distribution,
    glsm_obj$metadata$interaction,
    n_samples,
    glsm_obj$beta,
    glsm_obj$intercept
  )
  quantile_residuals = get_quantile_residuals(glsm_obj, fitted_values, vectorized_data$vectorized_y)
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
    # TODO: change back to default main
    # TODO: CHANGEMEBACK
    main = "Q-Q Plot Quantile Residuals"
    qqnorm(
      quantile_residuals,
      # main = "Q-Q Plot Quantile Residuals",
      main = main,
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
    if ((density_flag) || ((is.null(density) && (n_samples >= 200)))) {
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
  # TODO: CHANGEMEBACK
  # on.exit({par(mfrow = user_mfrow)})
}

#' Auxiliary function that computes the quantile residuals
get_quantile_residuals = function(
  glsm_obj,
  fitted_values,
  vectorized_y
) {
  n_samples = glsm_obj$metadata$n_samples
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
  x,
  confidence_level,
  number_of_repetitions
) {
  n_samples = glsm_obj$metadata$n_samples
  quantiles_matrix = matrix(NA, nrow = number_of_repetitions, ncol = (n_samples * (n_samples - 1)) / 2 )
  if (glsm_obj$metadata$interaction != "nre") {
    if (glsm_obj$metadata$interaction %in% c("nre_euclidean", "nre_inner_product")) {
      dim_without_nre = glsm_obj$metadata$dim_latent - 1
    } else {
      dim_without_nre = glsm_obj$metadata$dim_latent
    }
  }

  for(rep_number in 1:number_of_repetitions) {
    cat(paste0("\r", strrep(" ", 100)))
    cat(paste0(
      "\r Generating confidence bands. Progress: ",
      round(100 * (rep_number - 1) / number_of_repetitions, 2),
      "%")
    )
    ran_succesfully = FALSE
    while (!ran_succesfully) {
      try(
        {
          sim_data = rglsm(
            n_samples = n_samples,
            intercept = glsm_obj$intercept,
            beta = glsm_obj$beta,
            y_distribution = glsm_obj$metadata$y_distribution,
            interaction = glsm_obj$metadata$interaction,
            z = glsm_obj$z,
            x = x
          )
          sim_glsm = fit_glsm(
            x,
            sim_data$y,
            y_distribution = glsm_obj$metadata$y_distribution,
            interaction = glsm_obj$metadata$interaction,
            dim_latent = dim_without_nre,
            n_initializations = glsm_obj$metadata$n_initializations,
            max_iterations = glsm_obj$metadata$max_iterations,
            z_norm_threshold = glsm_obj$metadata$z_norm_threshold,
            tolerance = glsm_obj$metadata$tolerance,
            max_step_norm = glsm_obj$metadata$max_step_norm,
            verbose = F
          )
          ran_succesfully = TRUE
        },
        silent = TRUE
      )
    }
    # quantiles for residuals
    sim_data_vectorized_data = vectorize_y(n_samples, sim_data$y)
    fitted_values_sim = fitted_glsm_vectorized(
      x,
      sim_glsm$z,
      sim_glsm$metadata$y_distribution,
      sim_glsm$metadata$interaction,
      sim_glsm$metadata$n_samples,
      sim_glsm$beta,
      sim_glsm$intercept
    )
    quantile_residuals = get_quantile_residuals(sim_glsm, fitted_values_sim, sim_data_vectorized_data$vectorized_y)
    quantiles_matrix[rep_number, ] = sort(quantile_residuals)
  }
  get_lower_quantile = function(x) {quantile(x, (1 - confidence_level) / 2 )}
  get_upper_quantile = function(x) {quantile(x, (1 + confidence_level) / 2 )}
  lower_quantiles = apply(quantiles_matrix, 2, get_lower_quantile)
  upper_quantiles = apply(quantiles_matrix, 2, get_upper_quantile)
  confidence_band_info = list (
    residuals_lower_quantiles = lower_quantiles,
    residuals_upper_quantiles = upper_quantiles
  )
  cat(paste0("\r", strrep(" ", 100)))
  cat("\r Finished generating confidence bands!")

  return(confidence_band_info)
}
