library(stringr)
set.seed(1)

random_sim_cmd <- function(sim_id, beast_exe, opts, epi_xml) {
  not_valid <- TRUE
  while (not_valid) {
    r_lambda <- runif(n=1, min = 0.1, max = 0.2)
    r_mu <- runif(n=1, min=0.01, max =0.1)
    r_psi <- runif(n=1, min=0.01, max=0.1)
    r_omega <- runif(n=1, min=0.01, max=0.1)
    not_valid <- all(
      c(
        r_lambda / (r_mu + r_psi + r_omega) < 1
      )
    )
    if (not_valid) {
      message("re-simulating parameters...")
    }
  }
  str_interp("${beast_exe} ${opts} -D 'simId=${sim_id},lambda=${r_lambda},mu=${r_mu},psi=${r_psi},omega=${r_omega}' ${epi_xml}")
}

main <- function(args) {
  num_sims <- as.integer(args[1])
  all_cmds <- character(num_sims)
  for (ix in 1:num_sims) {
    sim_cmd <- random_sim_cmd(ix, "./lib/beast/bin/beast", "-seed 1 -overwrite", "epidemic-simulation.xml")
    all_cmds[ix] <- sim_cmd
  }
  writeLines(text=all_cmds, con="foo.txt")
}

if (!interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  main(args)
} else {
  for (ix in 1:3) {
    print(random_sim_cmd(ix, "./lib/beast/bin/beast", "-seed 1 -overwrite", "epidemic-simulation.xml"))
  }
}
