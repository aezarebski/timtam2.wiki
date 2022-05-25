suppressPackageStartupMessages(library(dplyr))
library(reshape2)
library(ggplot2)
library(magrittr)
suppressPackageStartupMessages(library(purrr))
library(jsonlite)
library(stringr)
library(cowplot)
library(xml2)
set.seed(1)

## _____________________________________________________________________________

#' Compute a posterior summary of the samples of a piece-wise constant function.
#'
#' @param ts the times at which there is a step.
#' @param vss the posterior samples of the value of the function at the step.
#'
step_function_cri <- function(ts, vss) {
  .ts <- c(head(ts, 1), rep(tail(head(ts, -1), -1), each = 2), tail(ts, 1))
  n <- length(.ts)
  result <- data.frame(
    t = .ts,
    lower_bound = rep(NA, n),
    median = rep(NA, n),
    upper_bound = rep(NA, n)
  )
  for (ix in seq.int(length(vss))) {
    summ <- as.numeric(quantile(x = vss[[ix]], probs = c(0.025, 0.5, 0.975)))
    .ix <- 2 * ix - 1
    result[.ix, 2:4] <- summ
    result[.ix + 1, 2:4] <- summ
  }
  return(result)
}

#' Read a BEAST2 log file into a data frame.
#'
#' @param filename is the path to the log file.
#'
#' @return data frame containing the samples.
#'
read_beast2_log <- function(filename) {
  read.csv(filename, sep = "\t", comment.char = "#")
}

#' Find the first matching node and return the named attribute
#'
#' @param x the XML document
#' @param xp the xpath
#' @param the attribute
#' @param as_numeric boolean for casting to numeric (default is FALSE)
#'
xml_find_attr <- function(x, xp, attr, as_numeric=FALSE) {
  a <- xml_attr(xml_find_first(x, xpath = xp), attr)
  if (!as_numeric) {
    a
  } else {
    as.numeric(a)
  }
}

#' Find the first matching node and set the named attribute
#'
#' @param x the XML document
#' @param xp the xpath
#' @param attr the attribute
#' @param v the value for the attribute
#'
xml_find_set_attr <- function(x, xp, attr, v) {
  n <- xml_find_first(x, xpath = xp)
  xml_set_attr(n, attr, v)
}

#' Find the first matching node and set the text to the given value
#'
#' @param x the XML document
#' @param xp the xpath
#' @param t the text to use
#'
xml_find_set_text <- function(x, xp, t) {
  n <- xml_find_first(x, xpath = xp)
  xml_set_text(n, value = t)
}

#' Format an XML file in place using js-beautify
#'
#' @param x is the filepath
#'
beautify_xml <- function(x) {
  system2(command = "html-beautify", args = c("-f", x, "-r"))
}

## _____________________________________________________________________________

## All the configuration is stored in \code{config.xml} but this is more
## convenient.
config <- read_xml("config.xml")
input_files <- list(
  log = xml_find_attr(config, "//mcmc", "logFileName")
)
output_files <- list(
  mcmc = xml_find_attr(config, "//files/figures", "mcmcDiagnostic"),
  r_eff = xml_find_attr(config, "//files/figures", "rEffectiveEstimate")
)

## _____________________________________________________________________________

true_mu <- xml_find_attr(config, "//parameters/epidemic/rate", "recovery", TRUE)
true_pop_size <- xml_find_attr(
  config,
  "//parameters/epidemic",
  "populationSize",
  TRUE)
## posterior_samples <- read_beast2_log(input_files$log) |>
##   select(starts_with("birthRate"), samplingRate.t, nuProb.t) |>
##   mutate(
##     r_eff_1 = birthRate.t.1 / (samplingRate.t + nuProb.t + true_mu),
##     r_eff_2 = birthRate.t.2 / (samplingRate.t + nuProb.t + true_mu),
##     r_eff_3 = birthRate.t.3 / (samplingRate.t + nuProb.t + true_mu)
##   )
posterior_samples <- read_beast2_log(input_files$log) |>
  select(starts_with("birthRate"), samplingRate.t, nuProb.t) |>
  mutate(
    r_eff_1 = birthRate.t.1 / (samplingRate.t + nuProb.t + true_mu),
    r_eff_2 = birthRate.t.2 / (samplingRate.t + nuProb.t + true_mu)
  )
lambda_change_times <-
  xml_find_attr(config, "//inference/lambda", "changeTimes") |>
  str_split(" ", simplify = TRUE) |>
  as.numeric()
sim_duration <- xml_find_attr(config, "//parameters/epidemic", "duration", TRUE)

sim_data <- read_json(xml_find_attr(config, "//files/figures", "plotData"))
sim_r_eff <- sim_data$rEffective |>
  map(as.data.frame) |>
  bind_rows()
## _____________________________________________________________________________

sf_times <- sim_duration - c(sim_duration, lambda_change_times, 0.0)
## sf_samples <- list(
##   posterior_samples$r_eff_1,
##   posterior_samples$r_eff_2,
##   posterior_samples$r_eff_3
## )
sf_samples <- list(
  posterior_samples$r_eff_1,
  posterior_samples$r_eff_2
)
estimate_cri <- step_function_cri(sf_times, sf_samples)

gg_r_eff <-
  ggplot() +
  geom_ribbon(
    data = estimate_cri,
    mapping = aes(x = t, ymin = lower_bound, ymax = upper_bound),
    alpha = 0.5
  ) +
  geom_line(
    data = estimate_cri,
    mapping = aes(x = t, y = median)
  ) +
  geom_line(
    data = sim_r_eff,
    mapping = aes(x = time, y = r_eff)
  ) +
  labs(x = "Days since outbreak began",
       y = "Effective reproduction number")

ggsave(filename = output_files$r_eff,
       plot = gg_r_eff,
       height = 10.5, width = 14.8,
       units = "cm")
