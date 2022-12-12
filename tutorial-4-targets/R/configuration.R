get_num_sims <- function() {
  60
}

config_r0 <- function() {
  runif(n = 1, min = 1.1, max = 1.5)
}

#' The net removal rate.
config_sigma <- function() {
  0.2
}

config_sim_duration <- function() {
  100.0 # days
}

#' The substitution rate (per site per day) and sequence length.
config_seq <- function() {
  list(rate = 1e-3, length = 1e3)
}

config_beast_template <- function() {
  "timtam-r0-empty.xml"
}

#' Sample from Dirichlet distribution.
#'
#' https://en.wikipedia.org/wiki/Dirichlet_distribution#From_gamma_distribution
#'
config_proportions <- function() {
  tmp <- rgamma(n = 3, shape = c(4, 1, 3), rate = 1)
  tmp / sum(tmp)
}

config_epi_log <- function(uid) {
  sprintf("out/tutorial-4-simulation-%s-output.log", uid)
}

config_epi_tree <- function(uid) {
  sprintf("out/tutorial-4-simulation-%s-output.tree", uid)
}

config_fasta <- function(uid) {
  sprintf("out/tutorial-4-id-%d-sequences.fasta", uid)
}

config_beast_xml <- function(uid) {
  sprintf("out/tutorial-4-id-%d-r0.xml", uid)
}

config_beast_log <- function(uid) {
  sprintf("out/tutorial-4-id-%d-r0-mcmc.log", uid)
}

config_chain_length <- function() {
  20000000
}

config_num_to_burn <- function() {
  0
}

config_prev_plot_filename <- function() {
  "out/prevalence-estimates.png"
}

config_r0_plot_filename <- function() {
  "out/r0-estimates.png"
}

config_min_ess <- function() {
  200
}

#' The coverage desired.
config_ci_prob <- function() {
  0.95
}

config_mcmc_summary_csv <- function() {
  "out/mcmc-summary.csv"
}

#' Number of seconds to run the simulation before timing out.
config_sim_timeout <- function() {
  ## 60 * 2
  4
}

#' Number of seconds to run the mcmc loop before timing out.
config_mcmc_timeout <- function() {
  60 * 60 * 1
}
