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

#' Formats a confidence interval output for the lsm summary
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

#' Formats parameter value for alignment in lsm summary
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

#' Print the summary of a fitted lsm model
#'
#' @param lsm_obj A fitted lsm object
#' @param digits Threshold for printing numeric values in the table
#' @param confint_level Confidence interval level displayed in the table
#'
#' @export
summary.lsm = function(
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
  cat("  hlikelihood value:", round(lsm_obj$hlikelihood, digits), "\n")
  cat("  variance type:", lsm_obj$metadata$var_type, "\n")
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

  param_value = lsm_obj$intercept
  # TODO: remember to check why there are negative values in var diagonal
  param_sd = sqrt(lsm_obj$beta_var[1, 1])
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
  dim_beta = length(lsm_obj$beta)
  for (i in 1:dim_beta) {
    param_value = lsm_obj$beta[i]
    param_sd = sqrt(lsm_obj$beta_var[i + 1, i + 1])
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
      paste0(rep("-", 31), collapse = ""),
      " Parameters (Z) ",
      paste(rep("-", 31), collapse = ""),
      "+\n"
    )
  )
  if (lsm_obj$metadata$z_distribution$name == "spherical_normal") {
    header = paste0(
      fill_with_spaces("  Coefficient"),
      fill_with_spaces("Estimated value"),
      "\n"
    )
    row = paste0(
      fill_with_spaces("  Sigma"),
      fill_with_spaces(
        format(round(lsm_obj$gamma$sd, digits), nsmall = digits)
      ),
      "\n"
    )
    cat(header)
    cat("\n")
    cat(row)
  }
  if (lsm_obj$metadata$z_distribution$name == "gmm") {
    n_groups = lsm_obj$gamma$G
    dim_latent = lsm_obj$gamma$d
    cat("  Number of groups:", n_groups, "\n")
    group_prob = format(
      round(lsm_obj$gamma$parameters$pro, digits),
      nsmall = digits
    )
    cat("  Group probabilities:", group_prob, "\n")
    cat("  ---Parameters--- \n")
    for (group in 1:n_groups) {
      cat(
        "  Group",
        group,
        "mean: ",
        format(
          round(lsm_obj$gamma$parameters$mean[, group], digits),
          nsmall = digits
        ),
        "\n"
      )
      cat(
        "  Group",
        group,
        "var: \n"
      )
      for (d in 1:dim_latent) {
        cat("  ",
          format(
            round(lsm_obj$gamma$parameters$variance$sigma[d, , group], digits),
            nsmall = digits
          ),
          "\n"
        )
      }
    }
    cat("\n")
  }

  cat(
    paste0(
      "+",
      paste0(rep("-", 78), collapse = ""),
      "+\n"
    )
  )
  ###
  return(invisible(lsm_obj))
}
