library(stringr)
library(xml2)
set.seed(1)

random_sim_cmd <- function(sim_id, beast_exe, opts, epi_xml) {
  not_valid <- TRUE
  while (not_valid) {
    sigma <- "config.xml" |>
      read_xml() |>
      xml_find_first("//simulation/netRemovalRate") |>
      xml_attr("value") |>
      as.numeric()
    r_r0 <- runif(n = 1, min = 1.1, max = 2.0)

    r_partition <- sort(runif(n = 2, min = 0.0, max = 1.0))
    r_mu <- sigma * r_partition[1]
    r_psi <- sigma * (r_partition[2] - r_partition[1])
    r_omega <- sigma * (1 - r_partition[2])

    r_lambda <- r_r0 * sigma

    sim_duration <- read_xml("config.xml") |>
      xml_find_first("//simulation/duration") |>
      xml_attr("value") |>
      as.numeric()
    not_valid <- all(
      c(
        r_lambda / (r_mu + r_psi + r_omega) < 1
      )
    )
    if (not_valid) {
      message("re-simulating parameters...")
    }
  }
  str_interp("${beast_exe} ${opts} -D 'simId=${sim_id},duration=${sim_duration},lambda=${r_lambda},mu=${r_mu},psi=${r_psi},omega=${r_omega}' ${epi_xml}")
}

main <- function(args) {
  num_sims <- as.integer(args[1])
  all_cmds <- character(num_sims)
  for (ix in 1:num_sims) {
    sim_cmd <- random_sim_cmd(ix, "./lib/beast/bin/beast", "-seed 1 -overwrite", "epidemic-simulation.xml")
    all_cmds[ix] <- sim_cmd
  }
  writeLines(text=all_cmds, con="run-simulations.sh")
}

if (!interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  main(args)
}
