get_num_sims <- function() {
  6
}

config_r0 <- function() {
  runif(n = 1, min = 1.1, max = 2.0)
}

#' The net removal rate.
config_sigma <- function() {
  0.2
}

get_sim_duration <- function() {
  75.0 # days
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
