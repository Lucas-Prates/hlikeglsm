#' Compute asymptotic normal symmetric confidence interval for the summary table
#'
#' @param estimated_value The parameter estimated value
#' @param sd Standard deviation of the estimator
#' @param level Confidence level for the interval
#'
#' @return A 2-tuple containing the (lower, upper) values of the confidence
#' interval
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

#' Completes a string with spaces to the right until it has a given size
#'
#' @param input_string The string to be formatted
#' @param total_size The final size of the string counting the number of spaces
#' to the right
#'
#' @return The formatted string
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

#' Formats a confidence interval output for the glsm summary
#'
#' @param confint_info 2-tuple containing the confidence interval information:
#' (lower, upper) values.
#' @param digits Digits threshold for printing
#'
#' @return The formated string with the confidence interval information
format_confint_str = function(confint_info, digits) {
  if (confint_info[1] < 0) {
    confint_str_prefix = paste0(
      "(",
      format(round(confint_info[1], digits), nsmall = digits)
    )
  } else {
    confint_str_prefix = paste0(
      "( ",
      format(round(confint_info[1], digits), nsmall = digits)
    )
  }
  if (confint_info[2] < 0) {
    confint_str_suffix = format(round(confint_info[2], digits), nsmall = digits)
  } else {
    confint_str_suffix = paste0(
      " ",
      format(round(confint_info[2], digits), nsmall = digits)
    )
  }
  confint_str = paste0(
    confint_str_prefix,
    " ; ",
    confint_str_suffix,
    ")",
    collapse = ""
  )
  return(confint_str)
}

#' Formats parameter value for alignment in glsm summary
#'
#' @param parameter_value Value of the parameter
#' @param digits Digits threshold for printing
format_parameter_value_str = function(parameter_value, digits) {
  if (parameter_value < 0) {
    parameter_value_str = format(
      round(parameter_value, digits),
      nsmall = digits
    )
  } else {
    parameter_value_str = paste0(
      " ",
      format(round(parameter_value, digits))
    )
  }
  return(parameter_value_str)
}

#' Print the summary of a fitted glsm model
#'
#' @param glsm_obj A fitted glsm object
#' @param digits Threshold for printing numeric values in the table
#' @param confint_level Confidence interval level displayed in the table
#'
#' @export
summary.glsm = function(
  glsm_obj,
  digits = max(3L, getOption("digits") - 3L),
  confint_level = 0.95,
  ...
) {
  cat(
    paste0(
      "+",
      paste0(rep("-", 32), collapse = ""),
      " glsm summary ",
      paste(rep("-", 32), collapse = ""),
      "+\n"
    )
  )
  ### print general info
  cat("  sample size:", glsm_obj$metadata$n_samples, "\n")
  cat("  dim latent:", glsm_obj$metadata$dim_latent, "\n")
  cat("  link:", glsm_obj$metadata$link, "\n")
  cat("  interaction:", glsm_obj$metadata$interaction, "\n")
  cat("  y distribution:", glsm_obj$metadata$y_distribution, "\n")
  cat("  hlikelihood value:", round(glsm_obj$hlikelihood, digits), "\n")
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
    fill_with_spaces("Estimated value"),
    fill_with_spaces("  Sd"),
    fill_with_spaces(
      paste0("Asymp. Conf. Int. ", round(100 * confint_level, 1), "%")
    ),
    "\n"
  )

  param_value = glsm_obj$intercept
  # TODO: remember to check why there are negative values in var diagonal
  param_sd = sqrt(glsm_obj$beta_var[1, 1])
  confint_info = compute_confint(param_value, param_sd, confint_level)
  row_intercept = paste0(
    fill_with_spaces("  (Intercept)"),
    fill_with_spaces(format_parameter_value_str(param_value, digits)),
    fill_with_spaces(paste0("  ", round(param_sd, digits))),
    fill_with_spaces(
      format_confint_str(confint_info, digits)
    ),
    "\n"
  )
  cat(header)
  cat("\n")
  cat(row_intercept)
  dim_beta = length(glsm_obj$beta)
  for (i in 1:dim_beta) {
    param_value = glsm_obj$beta[i]
    param_sd = sqrt(glsm_obj$beta_var[i + 1, i + 1])
    confint_info = compute_confint(param_value, param_sd, confint_level)
    row = paste0(
      fill_with_spaces(paste0("  Beta", i)),
      fill_with_spaces(format_parameter_value_str(param_value, digits)),
      fill_with_spaces(paste0("  ", round(param_sd, digits))),
      fill_with_spaces(
        format_confint_str(confint_info, digits)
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
      paste0(rep("-", 30), collapse = ""),
      " Parameters (Z-Y) ",
      paste(rep("-", 30), collapse = ""),
      "+\n"
    )
  )
  header = paste0(
    fill_with_spaces("  Coefficient"),
    fill_with_spaces("Estimated value"),
    "\n"
  )
  cat(header)
  cat("\n")
  interaction = glsm_obj$metadata$interaction
  if (interaction != "nre") {
    row = paste0(
      fill_with_spaces("  Sigma"),
      fill_with_spaces(
        format(round(glsm_obj$gamma$sd, digits), nsmall = digits)
      ),
      "\n"
    )
    cat(row)
  }
  if ((interaction == "nre") || (interaction == "nre_euclidean") || (interaction == "nre_inner_product")) {
    row = paste0(
      fill_with_spaces("  Sigma (NRE)"),
      fill_with_spaces(
        format(round(glsm_obj$gamma$nre_sd, digits), nsmall = digits)
      ),
      "\n"
    )
    cat(row)
  }
  if (glsm_obj$metadata$y_distribution == "normal") {
    row = paste0(
      fill_with_spaces("  Sigma Y|Z"),
      fill_with_spaces(
        format(round(glsm_obj$y_sd, digits), nsmall = digits)
      ),
      "\n"
    )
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
  return(invisible(glsm_obj))
}
