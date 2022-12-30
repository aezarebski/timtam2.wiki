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
suppressPackageStartupMessages(library(ggtree))
suppressPackageStartupMessages(library(tibble))
suppressPackageStartupMessages(library(treeio))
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

sim_duration <- 40.0
sim_traj <- "tutorial-8-simulation-output.traj"
sim_nexus <- "tutorial-8-simulation-output.trees"
agg_occ_csv <- "aggregated-occurrences.csv"
samples_fasta <- "sample-sequences.fasta"
trajectory_png <- "tutorial-8-simulation-trajectory.png"
occurrences_png <- "tutorial-8-occurrence-time-series.png"
recon_tree_stats_json <- "tutorial-8-recon-tree-summary.json"
seq_length <- 1000
seq_rate <- 1e-3

## _____________________________________________________________________________

make_record <- function(x) {
  x |>
    as.numeric() |>
    as.list() |>
    set_names(c("t", "R", "S", "psi", "I", "omega")) |>
    as.data.frame()
}

sim_data <- sim_traj |>
  readLines() |>
  pluck(2) |>
  str_split("\t") |>
  unlist() |>
  pluck(2) |>
  str_split(";") |>
  unlist() |>
  str_replace_all("(t|R|S|psi|I|omega)=", "") |>
  str_split(":") |>
  map(make_record) |>
  bind_rows()


final_prev <- tail(sim_data$I, 1)

plot_traj_df <- data.frame(
  time = sim_data$t,
  susceptible = sim_data$S,
  infectious = sim_data$I,
  noLongerInfectious = sim_data$R + sim_data$psi + sim_data$omega
) %>% melt(id.vars = "time")

gg_traj <- ggplot() +
  geom_line(
    data = plot_traj_df,
    mapping = aes(x = time, y = value, colour = variable)
  ) +
  scale_color_manual(
    values = c("blue", "red", "grey"),
    breaks = c("susceptible", "infectious", "noLongerInfectious"),
    labels = c("Sucseptible", "Infectious", "No longer infectious")
  ) +
  labs(
    x = "Day",
    y = "Number of people",
    colour = NULL,
    title = "Epidemic simulation",
    subtitle = "SIR model in a homogeneously mixing population"
  ) +
  theme_bw() +
  theme(
    legend.position = c(0.2, 0.5),
    legend.background = element_rect(fill = "white", colour = "grey20")
  )

ggsave(filename = trajectory_png,
       plot = gg_traj,
       height = 10.5, width = 14.8,
       units = "cm")

## _____________________________________________________________________________

recon_tree <- read.nexus(sim_nexus)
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
write.phyDat(seqs, samples_fasta, format = "fasta")

recon_tree_summary <- list(
  num_tips = length(recon_tree$tip.label),
  tree_height = max(node.depth.edgelength(recon_tree)),
  tree_length = sum(recon_tree$edge.length),
  fwd_time_first_seq = min(filter(sim_data, psi == 1)$t),
  fwd_time_last_seq = min(filter(sim_data, psi == max(psi))$t),
  fwd_time_tmrca =
    min(filter(sim_data, psi == max(psi))$t) -
    max(node.depth.edgelength(recon_tree))
)
jsonlite::write_json(
            x = recon_tree_summary,
            path = recon_tree_stats_json,
            auto_unbox = T,
            pretty = TRUE
          )

## _____________________________________________________________________________

occ_df <- data.frame(t = sim_data$t, cum_occ = sim_data$omega)
occ_df$inst_occ <- c(0, diff(occ_df$cum_occ))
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
            file = agg_occ_csv,
            sep = ",",
            row.names = FALSE)

gg_ts <- ggplot() +
  geom_point(
    data = filled_agg_df,
    mapping = aes(x = time, y = size)
  ) +
  labs(
    x = "Day",
    y = "Number of cases",
    title = "Epidemic time series",
    subtitle = "The number of unsequenced cases observed each day"
  ) +
  theme_bw()

ggsave(
  filename = occurrences_png,
  plot = gg_ts,
  height = 10.5, width = 14.8,
  units = "cm"
)
