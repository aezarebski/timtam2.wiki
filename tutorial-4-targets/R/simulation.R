make_uids <- function(num_sims) {
  seq.int(from = 1, to = num_sims)
}


simulate_parameters <- function(uid) {
  set.seed(uid)
  r0 <- config_r0()
  sigma <- config_sigma() # net removal rate
  props <- config_proportions()
  lambda <- r0 * sigma
  mu <- sigma * props[1]
  psi <- sigma * props[2]
  omega <- sigma * props[3]
  seq_params <- config_seq()
  list(
    sigma = sigma,
    r0 = r0,
    lambda = lambda,
    mu = mu,
    psi = psi,
    omega = omega,
    seq_length = seq_params$length,
    seq_rate = seq_params$rate,
    duration = config_sim_duration()
  )
}


simulate_epidemic <- function(uid, params) {
  data_string <-
    str_interp(
      "simId=$[d]{uid},duration=$[f]{duration},lambda=$[.5f]{lambda},mu=$[.5f]{mu},psi=$[.5f]{psi},omega=$[.5f]{omega}",
      as.environment(c(params, list(uid = uid)))
             )
  ps_return_val <- run_beast(
    "epidemic-simulation.xml",
    config_sim_timeout(),
    c("-D", data_string)
  )

  if (!ps_return_val$timeout) {
    sim_data <- read_remaster_simulation(uid)
    recon_tree <- ape::read.nexus(config_epi_tree(uid))
    result <- list(
      left = NULL,
      right = list(
        simulation = sim_data,
        recon_tree = recon_tree
      )
    )
  } else {
    result <- list(left = "Simulation timed out.", right = NULL)
  }
  return(result)
}


#' The multiple sequence alignment on the reconstructed tree.
simulate_genomes <- function(uid, sim, params) {
  output_fasta <- config_fasta(uid)
  if (is.null(sim$right)) {
    print("left on simulate_genomes")
    print(output_fasta)
    processx::run(command = "touch", args = output_fasta)
    return(sim)
  } else {
    sim_data <- sim$right$simulation
    recon_tree <- sim$right$recon_tree
  }

  tmp_tip_labs <- recon_tree$tip.label
  fwd_times_rel <- recon_tree |>
    node.depth.edgelength() |>
    head(length(tmp_tip_labs))

  ix <- nrow(sim_data)
  while (ix > 1) {
    if (sim_data[ix, "psi"] > sim_data[ix - 1, "psi"]) {
      last_seq_time <- sim_data[ix, "t"]
      break
    }
    ix <- ix - 1
  }
  rm(ix)

  fwd_times <- last_seq_time + fwd_times_rel - max(fwd_times_rel)
  recon_tree$tip.label <- sprintf("%s_%f", tmp_tip_labs, fwd_times)

  seqs <-
    phangorn::simSeq(recon_tree, l = params$seq_length, rate = params$seq_rate)
  phangorn::write.phyDat(seqs, output_fasta, format = "fasta")
  list(left = NULL, right = output_fasta)
}


#' Aggregate the point process of observations into a time series.
time_series_df <- function(sim, fasta_fp) {
  if (is.null(sim$left)) {
    sim_data <- sim$right$simulation
  } else {
    return(sim)
  }

  if (tail(sim_data$omega, 1) < 1) {
    print(tail(sim_data, 5))
    stop("Invalid simulation data! Check the number of omega events")
  }
  occ_df <- data.frame(t = sim_data$t, cum_occ = sim_data$omega)
  occ_df$inst_occ <- c(0, diff(occ_df$cum_occ))
  ## The following line computes the daily number of cases, this relies on a
  ## resolution of one unit of time!
  agg_occs <- table(ceiling(occ_df[occ_df$inst_occ == 1, ]$t))
  agg_df <- data.frame(
    time = as.integer(names(agg_occs)),
    num_occ = as.integer(agg_occs)
  )

  padding_df <- data.frame(time = seq.int(max(agg_df$time)), empty_obs = 0)
  agg_occ_df <- full_join(x = padding_df, y = agg_df, by = "time") |>
    mutate(size = ifelse(is.na(num_occ), empty_obs, num_occ)) |>
    select(time, size)

  last_sample_time <- fasta_fp |>
    read.dna(format = "fasta") |>
    labels() |>
    str_match(pattern = "[0-9.]+$") |>
    as.numeric() |>
    max()

  list(
    left = NULL,
    right = data.frame(
      times = last_sample_time - agg_occ_df$time,
      sizes = agg_occ_df$size
    )
  )
}


make_beast_xml <- function(uid, fasta_fp, disaster_df, params) {
  beast_root <- xml2::read_xml(config_beast_template())
  data_node <- xml2::xml_find_first(beast_root, "//data")
  msa <- ape::read.FASTA(fasta_fp)

  for (ix in seq.int(msa)) {
    leaf_name <- names(msa[ix])
    leaf_seq <- stringr::str_flatten(as.character(msa)[[ix]])
    seq_node <- xml2::read_xml("<sequence spec='beast.base.evolution.alignment.Sequence' totalcount='4'></sequence>")
    xml2::xml_set_attr(
      seq_node, attr = "id", value = stringr::str_flatten(c("seq_", leaf_name))
    )
    xml2::xml_set_attr(seq_node, attr = "taxon", value = leaf_name)
    xml2::xml_set_attr(seq_node, attr = "value", value = leaf_seq)
    xml2::xml_add_child(data_node, seq_node)
  }

  d_time_node <- xml2::xml_find_first(beast_root, "//disasterTimes")
  xml2::xml_set_text(x = d_time_node, value = numeric_as_ssv(disaster_df$times))
  d_size_node <- xml2::xml_find_first(beast_root, "//disasterSizes")
  xml2::xml_set_text(x = d_size_node, value = numeric_as_ssv(disaster_df$sizes))

  trait_node <- xml2::xml_find_first(beast_root, "//state/tree/trait")
  trait_val <- str_flatten(
    map_chr(names(msa), \(n) sprintf("%s=%s", n, str_extract(n, "[.0-9]+$"))),
    collapse = ","
  )
  xml2::xml_set_attr(trait_node, attr = "value", value = trait_val)

  sigma_node <- xml2::xml_find_first(beast_root, "//distribution/sigma")
  xml2::xml_set_text(sigma_node, value = as.character(params$sigma))

  origin_time_node <-
    xml2::xml_find_first(beast_root, "//distribution/originTime")
  sim_duration <- params$duration
  xml2::xml_set_text(origin_time_node, value = as.character(sim_duration))
  init_tree_node <-
    xml2::xml_find_first(beast_root, "//init[@spec='RandomTree']")
  xml2::xml_set_attr(
    init_tree_node,
    attr = "rootHeight",
    value = as.character(sim_duration - 0.1)
  )

  output_xml <- config_beast_xml(uid)
  xml2::write_xml(beast_root, output_xml)
  beautify_xml(output_xml)
  output_xml
}
