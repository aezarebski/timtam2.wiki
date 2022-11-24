library(stringr)
library(xml2)
library(jsonlite)

random_sim_cmd <- function(sim_id, beast_exe, opts, epi_xml, out_json) {
  not_valid <- TRUE
  while (not_valid) {
    sigma <- "config.xml" |>
      read_xml() |>
      xml_find_first("//simulation/netRemovalRate") |>
      xml_attr("value") |>
      as.numeric()
    r_r0 <- runif(n = 1, min = 1.1, max = 2.0)

    ## r_partition <- sort(runif(n = 2, min = 0.0, max = 1.0))
    ## r_mu <- sigma * r_partition[1]
    ## r_psi <- sigma * (r_partition[2] - r_partition[1])
    ## r_omega <- sigma * (1 - r_partition[2])

    ## Sample from the Dirichlet distribution to provide a little extra control
    ## over the distribution of the points. The following assumes that there is
    ## about half going unobserved and the split between cases and sequences is
    ## 3-to-1
    r_portions <-
      rgamma(n = 3, shape = c(4,1,3), rate = 1) |>
      (\(x) x / sum(x))()
    r_mu <- sigma * r_portions[1]
    r_psi <- sigma * r_portions[2]
    r_omega <- sigma * r_portions[3]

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
  write_json(
    x = list(r0 = r_r0),
    path = out_json,
    pretty = TRUE,
    auto_unbox = TRUE
  )
  str_interp("${beast_exe} ${opts} -D 'simId=${sim_id},duration=${sim_duration},lambda=${r_lambda},mu=${r_mu},psi=${r_psi},omega=${r_omega}' ${epi_xml}")
}

main <- function(args) {
  from_sim_num <- as.integer(args[1])
  to_sim_num <- as.integer(args[2])
  set.seed(from_sim_num)
  all_cmds <- sapply(
    seq.int(from_sim_num, to_sim_num),
    function(ix) {
      random_sim_cmd(
        ix,
        "./lib/beast/bin/beast",
        "-seed 1 -overwrite",
        "epidemic-simulation.xml",
        sprintf("out/tutorial-4-id-%d-simulation.json", ix)
      )
    }
  )
  writeLines(text=all_cmds, con=sprintf("run-simulations-%d.sh", from_sim_num))
}

if (!interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  main(args)
}
