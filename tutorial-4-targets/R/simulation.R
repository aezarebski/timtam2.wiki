make_uids <- function(num_sims) {
  seq.int(from = 1, to = num_sims)
}

simulate_parameters <- function(uid) {
  set.seed(uid)
  r0 <- random_r0()
  stop("continue to move stuff over from run-simulations.R")
  list(r0 = r0)
}

simulate_epidemic <- function(uid, params) {
}

reconstructed_tree <- function(uid, epidemic) {
}

simulate_genomes <- function(uid, tree) {
}
