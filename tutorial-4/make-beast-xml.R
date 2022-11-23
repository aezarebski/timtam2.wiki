library(ape)
suppressPackageStartupMessages(library(dplyr))
library(ggplot2)
library(jsonlite)
library(phangorn)
suppressPackageStartupMessages(library(purrr))
library(reshape2)
library(stringr)
library(xml2)
library(magrittr)
set.seed(1)

## Define some hex codes to use as a colour scheme. These
## are from the ColorBrewer2 project:
## \code{https://colorbrewer2.org/}
my_colours <- list(
  truth = list(dark = "#d73027", light = "#fee090"),
  estimate = list(dark = "#4575b4", light = "#e0f3f8"),
  other = list(
    grey = list(
      light = "#e0e0e0",
      medium = "#999999",
      dark = "#4d4d4d"
    )
  )
)

## _____________________________________________________________________________

make_trajectory_plot <- function(sim_data, summary_json, trajectory_png) {
  plot_traj_df <- data.frame(
    time = sim_data$t,
    infectious = sim_data$x,
    noLongerInfectious = sim_data$psi + sim_data$mu + sim_data$omega
  ) %>% melt(id.vars = "time")

  write_json(
    x = list(
      final_prevalence = tail(sim_data$x, 1),
      total_sequences = tail(sim_data$psi, 1),
      total_occurrences = tail(sim_data$omega, 1)
    ),
    path = summary_json
  )

  gg_traj <- ggplot() +
    geom_line(
      data = plot_traj_df,
      mapping = aes(x = time, y = value, linetype = variable)
    ) +
    scale_linetype_manual(
      values = c(1,2),
      breaks = c("infectious", "noLongerInfectious"),
      labels = c("Infectious", "No longer infectious")
    ) +
    labs(
      x = "Day",
      y = "Number of people",
      linetype = NULL,
      title = "Epidemic simulation",
      subtitle = sprintf(
        "Exponential growth ending with %d infectious",
        tail(sim_data$x, 1)
      )
    ) +
    theme_bw() +
    theme(
      legend.position = c(0.2, 0.75)
    )

  ggsave(filename = trajectory_png,
         plot = gg_traj,
         height = 10.5, width = 14.8,
         units = "cm")
}

make_sequence_dataset <- function(sim_data, seq_len, seq_rate, input_nexus, output_fasta) {
  recon_tree <- read.nexus(input_nexus)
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

  seqs <- simSeq(
    recon_tree,
    l = seq_length,
    rate = seq_rate
  )
  write.phyDat(seqs, output_fasta, format = "fasta")
}

make_time_series_dataset <- function(sim_data, output_csv) {
  if (tail(sim_data$omega, 1) < 1 ) {
    print(tail(sim_data, 5))
    print(output_csv)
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
  filled_agg_df <- full_join(x = padding_df, y = agg_df, by = "time") %>%
    mutate(size = ifelse(is.na(num_occ), empty_obs, num_occ)) %>%
    select(time, size)

  write.table(x = filled_agg_df,
              file = output_csv,
              sep = ",",
              row.names = FALSE)
}

get_disaster_data <- function(time_series_csv, input_fasta) {
  fasta_seqs <- read.dna(input_fasta, format = "fasta")
  taxon_strings <- labels(fasta_seqs)
  last_sample_time <- taxon_strings %>%
    str_match(pattern = "[0-9.]+$") %>%
    as.numeric() %>%
    max()

  agg_occ_df <- read.csv(time_series_csv)
  disaster_times <- str_flatten(
    string = last_sample_time - agg_occ_df$time,
    collapse = " "
  )
  disaster_sizes <- str_flatten(
    string = agg_occ_df$size,
    collapse = " "
  )

  return(list(times = disaster_times, sizes = disaster_sizes))
}

generate_msa_and_figures <- function(sim_traj, summary_json, trajectory_png, seq_len,
                                     seq_rate, input_nexus, output_fasta,
                                     output_csv) {
  sim_data <- sim_traj |>
    readLines() |>
    pluck(2) |>
    str_split("\t") |>
    unlist() |>
    tail(1) |>
    str_split(";") |>
    unlist() |>
    str_split(":") |>
    map(\(x) eval(parse(text= paste0(c("data.frame(", paste0(tolower(x), collapse=","), ")"), collapse="")))) |>
    bind_rows()

  make_trajectory_plot(sim_data, summary_json, trajectory_png)
  make_sequence_dataset(sim_data, seq_len, seq_rate, input_nexus, output_fasta)
  make_time_series_dataset(sim_data, output_csv)
}


#' Format an XML file in place using js-beautify
#'
#' @param x is the filepath
#'
beautify_xml <- function(x) {
  system2(command = "html-beautify", args = c("-f", x, "-r"))
}

## _____________________________________________________________________________

make_beast_xml <- function(output_xml, input_fasta,
                           time_series_csv, xml_template) {
  beast <- read_xml(xml_template)
  data_node <- xml_find_first(beast, "//data")
  msa <- read.FASTA(input_fasta)
  for (ix in seq.int(msa)) {
    leaf_name <- names(msa[ix])
    leaf_seq <- str_flatten(as.character(msa)[[ix]])
    seq_node <- read_xml("<sequence spec='beast.base.evolution.alignment.Sequence' totalcount='4'></sequence>")
    xml_set_attr(
      seq_node, attr = 'id', value = str_flatten(c("seq_", leaf_name))
    )
    xml_set_attr(seq_node, attr = 'taxon', value = leaf_name)
    xml_set_attr(seq_node, attr = 'value', value = leaf_seq)
    xml_add_child(data_node, seq_node)
  }

  d_data <- get_disaster_data(time_series_csv, input_fasta)
  d_time_node <- xml_find_first(beast, "//disasterTimes")
  xml_set_text(x = d_time_node, value=d_data$times)
  d_size_node <- xml_find_first(beast, "//disasterSizes")
  xml_set_text(x = d_size_node, value=d_data$sizes)

  trait_node <- xml_find_first(beast, "//state/tree/trait")
  trait <- \(n) str_extract(n, "[.0-9]+$")
  trait_val <- str_flatten(
    map_chr(names(msa), \(n) sprintf("%s=%s", n, trait(n))),
    collapse=","
  )
  xml_set_attr(trait_node, attr = 'value', value = trait_val)

  sigma_node <- xml_find_first(beast, "//distribution/sigma")
  sigma_val <- "config.xml" |>
    read_xml() |>
    xml_find_first("//simulation/netRemovalRate") |>
    xml_attr("value")
  xml_set_text(sigma_node, value = sigma_val)

  origin_time_node <- xml_find_first(beast, "//distribution/originTime")
  sim_duration <- read_xml("config.xml") |>
    xml_find_first("//simulation/duration") |>
    xml_attr("value")
  xml_set_text(origin_time_node, value = sim_duration)
  init_tree_node <- xml_find_first(beast, "//init[@spec='RandomTree']")
  xml_set_attr(
    init_tree_node,
    attr = 'rootHeight',
    value = as.character(as.numeric(sim_duration) - 0.1)
  )

  write_xml(beast, output_xml)
  beautify_xml(output_xml)
}

## _____________________________________________________________________________


seq_length <- 1000
seq_rate <- 1e-3
xml_template <- "timtam-r0-empty.xml"

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) {
   from_sim_num <- as.integer(args[1])
   to_sim_num <- as.integer(args[2])
} else {
  from_sim_num <- 1
  to_sim_num <- 5
}

for (sim_id in seq.int(from_sim_num, to_sim_num)) {
  sim_traj <- sprintf("out/tutorial-4-simulation-%d-output.log", sim_id)
  trajectory_png <- sprintf("out/tutorial-4-id-%d-trajectory.png", sim_id)
  input_nexus <- sprintf("out/tutorial-4-simulation-%d-output.tree", sim_id)
  output_fasta <- sprintf("out/tutorial-4-id-%d-sequences.fasta", sim_id)
  output_csv <- sprintf("out/tutorial-4-id-%d-time-series.csv", sim_id)
  output_xml <- sprintf("out/tutorial-4-id-%d-r0.xml", sim_id)
  summary_json <- sprintf("out/tutorial-4-id-%d-summary.json", sim_id)

  generate_msa_and_figures(
    sim_traj, summary_json, trajectory_png, seq_length, seq_rate, input_nexus,
    output_fasta, output_csv
  )
  make_beast_xml(output_xml, output_fasta, output_csv, xml_template)
}

## _____________________________________________________________________________
