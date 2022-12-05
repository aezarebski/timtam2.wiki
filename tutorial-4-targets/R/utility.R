

#' Read a BEAST2 log file into a data frame.
#'
#' @param filename is the path to the log file.
#' @param burn is the number to remove from the start.
#' @param take_last is the number to take from the end.
#'
#' @return data frame containing the samples.
#'
read_beast2_log <- function(filename, burn=0, take_last=NA) {
  y <- read.csv(filename, sep = "\t", comment.char = "#")
  if (is.na(take_last) & burn >= 0) {
    return(tail(y, nrow(y) - burn))
  } else if (!is.na(take_last) & burn == 0) {
    return(tail(y, take_last))
  } else {
    stop("Unsupported arguments given to read_beast2_log.")
  }
}


#' Format an XML file in place using js-beautify
#'
#' @param x is the filepath
#'
beautify_xml <- function(x) {
  system2(command = "html-beautify", args = c("-f", x, "-r"))
}


#' Turn a numeric vector into a space separated string of values.
numeric_as_ssv <- function(xs) {
  if (is.numeric(xs)) {
    stringr::str_flatten(
               string = as.character(xs),
               collapse = " "
             )
  } else {
    stop("non-numeric value given to numeric_as_ssv.")
  }
}

run_beast <- function(beast_xml, ...) {
  exe <- "./lib/beast/bin/beast"
  args <- c(..., beast_xml)
  ## processx::run(command = exe, args = args)
  processx::run(command = exe, args = args,
                timeout = 1 * 60 * 60, # seconds
                error_on_status = FALSE)
}

run_beast_xml <- function(beast_xml, log_file, num_to_burn, ...) {
  run_beast(beast_xml, ...)
  read_beast2_log(log_file, burn = num_to_burn) |>
    dplyr::mutate(log_file = log_file) |>
    dplyr::select(-Sample, -clockRate)
}

ci_from_samples <- function(x) {
  as.numeric(quantile(x, probs = c(0.025, 0.500, 0.975)))
}

#' Hypothesis test on the binomial probability.
#'
#' @param x_obs integer number of successes observed.
#' @param size integer number of tests carried out.
#' @param prob probability of success in each test
#'
calibration_test <- function(x_obs, size, prob=0.95) {
  pmf_vals <- dbinom(x = 0:size, prob = prob, size = size)
  obs_prob <- dbinom(x = x_obs, prob = prob, size = size)
  mask <- pmf_vals <= obs_prob
  p_val <- sum(pmf_vals[mask])
  list(
    p_val = p_val,
    reject_null = p_val < 0.05
  )
}
