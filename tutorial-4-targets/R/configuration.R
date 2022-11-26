get_num_sims <- function() {
  6
}

random_r0 <- function() {
  runif(n = 1, min = 1.1, max = 2.0)
}

#' The net removal rate.
random_sigma <- function() {
  0.2
}

get_sim_duration <- function() {
  75.0 # days
}
