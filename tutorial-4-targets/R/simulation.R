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
  seq_params <- config_seq()
  list(
    r0 = r0,
    lambda = lambda,
    mu = mu,
    psi = psi,
    omega = omega,
    seq_length = seq_params$length,
    seq_rate = seq_params$rate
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
    map(function(x) eval(parse(text = paste0(c("data.frame(", paste0(tolower(x), collapse = ","), ")"), collapse = "")))) |>
    bind_rows()

  recon_tree <- ape::read.nexus(config_epi_tree(uid))

  list(
    simulation = sim_data,
    recon_tree = recon_tree
  )
}


#' The multiple sequence alignment on the reconstructed tree.
simulate_genomes <- function(uid, recon_tree, sim_data, params) {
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
  output_fasta <- config_fasta(uid)
  phangorn::write.phyDat(seqs, output_fasta, format = "fasta")
  output_fasta
}


#' Aggregate the point process of observations into a time series.
time_series_df <- function(sim_data, fasta_fp) {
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

  data.frame(
    times = last_sample_time - agg_occ_df$time,
    sizes = agg_occ_df$size)
}


make_beast_xml <- function(uid, fasta_fp, disaster_df) {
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
  stop("need to turn these numeric vectors into space separated strings")
  xml2::xml_set_text(x = d_time_node, value = disaster_df$times)
  d_size_node <- xml2::xml_find_first(beast_root, "//disasterSizes")
  xml2::xml_set_text(x = d_size_node, value = disaster_df$sizes)






  stop("this code needs fixing...")
  ## trait_node <- xml2::xml_find_first(beast_root, "//state/tree/trait")
  ## trait_val <- str_flatten(
  ##   map_chr(names(msa), \(n) sprintf("%s=%s", n, str_extract(n, "[.0-9]+$"))),
  ##   collapse = ","
  ## )
  ## xml2::xml_set_attr(trait_node, attr = "value", value = trait_val)

  ## sigma_node <- xml2::xml_find_first(beast_root, "//distribution/sigma")
  ## sigma_val <- "config.xml" |>
  ##   read_xml() |>
  ##   xml2::xml_find_first("//simulation/netRemovalRate") |>
  ##   xml2::xml_attr("value")
  ## xml2::xml_set_text(sigma_node, value = sigma_val)

  ## origin_time_node <- xml2::xml_find_first(beast_root, "//distribution/originTime")
  ## sim_duration <- read_xml("config.xml") |>
  ##   xml2::xml_find_first("//simulation/duration") |>
  ##   xml2::xml_attr("value")
  ## xml2::xml_set_text(origin_time_node, value = sim_duration)
  ## init_tree_node <- xml2::xml_find_first(beast_root, "//init[@spec='RandomTree']")
  ## xml2::xml_set_attr(
  ##   init_tree_node,
  ##   attr = "rootHeight",
  ##   value = as.character(as.numeric(sim_duration) - 0.1)
  ## )






  output_xml <- config_beast_xml(uid)
  xml2::write_xml(beast_root, output_xml)
  beautify_xml(output_xml)
  output_xml
}
