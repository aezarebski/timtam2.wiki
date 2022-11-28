make_uids <- function(num_sims) {
  seq.int(from = 1, to = num_sims)
}

simulate_parameters <- function(uid) {
  set.seed(uid)
  r0 <- config_r0()
  sigma <- config_sigma()
  props <- config_proportions()
  lambda <- r0 * sigma
  mu <- sigma * props[1]
  psi <- sigma * props[2]
  omega <- sigma * props[3]
  list(
    r0 = r0,
    lambda = lambda,
    mu = mu,
    psi = psi,
    omega = omega
  )
}

simulate_epidemic <- function(uid, params) {
  exe <- "./lib/beast/bin/beast"
  args <- c("-D", sprintf('simId=%s,duration=60,lambda=0.267791559365578,mu=0.0940954433510937,psi=0.00270030984542121,omega=0.103204246803485', uid), 'epidemic-simulation.xml')
  processx::run(command = exe, args = args)

  ## TODO Clean up this mess!
  sim_data <- uid |>
    config_epi_log() |>
    readLines() |>
    pluck(2) |>
    str_split("\t") |>
    unlist() |>
    tail(1) |>
    str_split(";") |>
    unlist() |>
    str_split(":") |>
    map(\(x) eval(parse(text = paste0(c("data.frame(", paste0(tolower(x), collapse = ","), ")"), collapse = "")))) |>
    bind_rows()

  recon_tree <- read.nexus(config_epi_tree(uid))

  list(
    simulation = sim_data,
    recon_tree = recon_tree
  )
}

simulate_genomes <- function(recon_tree, params) {
  stop("pull make_sequence_dataset in from make-beast-xml.R")
}
