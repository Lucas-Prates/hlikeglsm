#' Compute asymptotic normal symmetric confidence interval for the summary table
compute_confint = function(
  estimated_value,
  sd,
  level
) {
  normal_q = (1 + level) / 2
  lower = estimated_value - sd * qnorm(normal_q)
  upper = estimated_value + sd * qnorm(normal_q)
  return(c(lower, upper))
}

#' Complements a string with spaces until it meets a given size
fill_with_spaces = function(
  input_string,
  total_size = 19
) {
  n_spaces = max(1, total_size - nchar(input_string))
  formated_string = paste0(
    input_string,
    paste0(rep(" ", n_spaces), collapse = "")
  )
  return(formated_string)
}

#' Print the summary of a fitted lsm model
#' @export
summary.lsm = function (
  lsm_obj,
  digits = max(3L, getOption("digits") - 3L),
  confint_level = 0.95,
  ...
) {
  cat(
    paste0(
      "+",
      paste0(rep("-", 32), collapse = ""),
      " LSM  summary ",
      paste(rep("-", 32), collapse = ""),
      "+\n"
    )
  )
  ### print general info
  cat("  sample size:", lsm_obj$metadata$n_samples, "\n")
  cat("  dim latent:", lsm_obj$metadata$dim_latent, "\n")
  cat("  Z_distribution:", lsm_obj$metadata$z_distribution$name, "\n")
  cat("  link:", lsm_obj$metadata$link, "\n")
  cat("  similarity:", lsm_obj$metadata$similarity, "\n")
  ###

  ### print beta info
  cat(
    paste0(
      "+",
      paste0(rep("-", 36), collapse = ""),
      " Beta ",
      paste(rep("-", 36), collapse = ""),
      "+\n"
    )
  )
  header = paste0(
    fill_with_spaces("  Coefficient"),
    fill_with_spaces("  Estimated value"),
    fill_with_spaces("  Sd"),
    fill_with_spaces(
      paste0("Asymp. Conf. Int. ", round(100 * confint_level, 1), "%")
    ),
    "\n"
  )

  param_value = lsm_obj$intercept
  # TODO: remember to check why there are negative values in var diagonal
  param_sd = sqrt(abs(lsm_obj$beta_var[1, 1]))
  confinf_info = compute_confint(param_value, param_sd, confint_level)
  row_intercept = paste0(
    fill_with_spaces("  (Intercept)"),
    fill_with_spaces(paste0("  ", round(param_value, digits))),
    fill_with_spaces(paste0("  ", round(param_sd, digits))),
    fill_with_spaces(
      paste0(
        round(confinf_info[1], digits),
        ",",
        round(confinf_info[2], digits),
        collapse = ""
      )
    ),
    "\n"
  )
  cat(header)
  cat("\n")
  cat(row_intercept)
  for (i in 1:length(lsm_obj$beta)) {
    param_value = lsm_obj$beta[i]
    param_sd = sqrt(abs(lsm_obj$beta_var[i + 1, i + 1]))
    confinf_info = compute_confint(param_value, param_sd, confint_level)
    row = paste0(
      fill_with_spaces(paste0("  Beta", i)),
      fill_with_spaces(paste0("  ", round(param_value, digits))),
      fill_with_spaces(paste0("  ", round(param_sd, digits))),
      fill_with_spaces(
        paste0(
          round(confinf_info[1], digits),
          ",",
          round(confinf_info[2], digits),
          collapse = ""
        )
      ),
      "\n"
    )
    cat(row)
  }
  ###

  ### Print gamma info
  cat(
    paste0(
      "+",
      paste0(rep("-", 33), collapse = ""),
      " Gamma  (Z) ",
      paste(rep("-", 33), collapse = ""),
      "+\n"
    )
  )
  header = paste0(
    fill_with_spaces("  Coefficient"),
    fill_with_spaces("  Estimated value"),
    "\n"
  )
  if (lsm_obj$metadata$z_distribution$name == "spherical_normal") {
    row = paste0(
      fill_with_spaces("  Sigma"),
      fill_with_spaces(round(lsm_obj$gamma$sd, digits)),
      "\n"
    )
    cat(header)
    cat("\n")
    cat(row)
  }
  cat(
    paste0(
      "+",
      paste0(rep("-", 78), collapse = ""),
      "+\n"
    )
  )
  ###
  invisible(lsm_obj)
}
