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
library(lubridate)
suppressPackageStartupMessages(library(ggtree))
suppressPackageStartupMessages(library(tibble))
suppressPackageStartupMessages(library(treeio))
set.seed(1)

## Define some hex codes to use as a colour scheme. These are from the
## ColorBrewer2 project: \code{https://colorbrewer2.org/}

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

## Define a function to convert numeric days to a lubridate period.

#' @title Convert numeric days to a lubridate period
#'
#' @param x A numeric vector of days.
#'
#' @return A lubridate period object.
#'
days_to_period <- function(x) {
  seconds(round(x * 24 * 60 * 60))
}

## Read relevant information from the SIR simulation XML to avoid
## hard-coding it here.

stopifnot(file.exists("epidemic-simulation.xml"))
sim_xml <- read_xml("epidemic-simulation.xml")
sim_duration <-
  sim_xml |>
  xml_find_first("//trajectory") |>
  xml_attr("maxTime") |>
  as.numeric()
sim_nexus <-
  sim_xml |>
  xml_find_first(xpath = "//logger[@mode='tree']") |>
  xml_attr("fileName")
stopifnot(file.exists(sim_nexus))
sim_traj <-
  sim_xml |>
  xml_find_first(xpath = "//logger[not(@mode)]") |>
  xml_attr("fileName")
stopifnot(file.exists(sim_traj))
sim_surv_change_time <-
  sim_xml |>
  xml_find_first(xpath = "//reaction[@changeTimes]") |>
  xml_attr("changeTimes") |>
  as.numeric()

sim_datetime_0 <- ymd_hms("2023-08-01 00:00:00")
sim_surv_start <- sim_datetime_0 + days_to_period(sim_surv_change_time)
sim_datetime_n <- sim_datetime_0 + days_to_period(sim_duration)

## Define the parameters for the simulation of the sequence evolution
## on top of the sampled tree..

seq_length <- 1000
seq_rate <- 1e-3

## Define the output files to use.

agg_occ_csv <- "aggregated-occurrences.csv"
samples_fasta <- "sample-sequences.fasta"
trajectory_png <- "tutorial-3-simulation-trajectory.png"
occurrences_png <- "tutorial-3-occurrence-time-series.png"
recon_tree_stats_json <- "tutorial-3-recon-tree-summary.json"

## ___________________________________________________________________

make_record <- function(x) {
  x |>
    as.numeric() |>
    as.list() |>
    set_names(c("t", "R", "S", "psi", "I", "omega")) |>
    as.data.frame()
}

sim_data <-
  sim_traj |>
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
  bind_rows() |>
  mutate(datetime = sim_datetime_0 + days_to_period(t))

final_prev <- tail(sim_data$I, 1)

plot_traj_df <- data.frame(
  datetime = sim_data$datetime,
  susceptible = sim_data$S,
  infectious = sim_data$I,
  noLongerInfectious = sim_data$R + sim_data$psi + sim_data$omega
) %>% melt(id.vars = "datetime")

gg_traj <-
  ggplot() +
  geom_line(
    data = plot_traj_df,
    mapping = aes(x = datetime, y = value, colour = variable),
    linewidth = 1.5
  ) +
  scale_color_manual(
    values = c("blue", "red", "grey"),
    breaks = c("susceptible", "infectious", "noLongerInfectious"),
    labels = c("Sucseptible", "Infectious", "No longer infectious")
  ) +
  scale_x_datetime(
    limits = c(sim_datetime_0, sim_datetime_n)
  ) +
  geom_vline(
    xintercept = c(sim_datetime_0, sim_surv_start, sim_datetime_n)
  ) +
  labs(
    x = "Date",
    y = "Number of people",
    colour = NULL,
    title = "Epidemic simulation",
    subtitle = sprintf(
      "SIR model in a homogeneously mixing population\nstarting %s",
      sim_datetime_0
    )
  ) +
  theme_bw() +
  theme(
    legend.position = c(0.2, 0.5),
    legend.background = element_rect(fill = "white", colour = "grey20"),
    legend.text = element_text(size = 10),
    axis.title = element_text(size = 13)
  )

ggsave(filename = trajectory_png,
       plot = gg_traj,
       ## height = 14.8, width = 21.0, # A5
       height = 10.5, width = 14.8, # A6
       ## height = 7.4, width = 10.5, # A7
       units = "cm")

## ___________________________________________________________________

recon_tree <- read.nexus(sim_nexus)
tmp_tip_labs <- recon_tree$tip.label
fwd_times_rel <-
  recon_tree |>
  node.depth.edgelength() |>
  head(length(tmp_tip_labs))

ix <- nrow(sim_data)
while (ix > 1) {
  if (sim_data[ix, "psi"] > sim_data[ix - 1, "psi"]) {
    last_seq_datetime <- sim_data[ix, "datetime"]
    break
  }
  ix <- ix - 1
}
rm(ix)

## NOTE this relabelling of the tips only changes the labels,
## internally, the tree leaves are still at their exact depths.
fwd_datetimes <-
  last_seq_datetime + days_to_period(fwd_times_rel - max(fwd_times_rel))
seq_date_strs <- fwd_datetimes |> floor_date("day") |> as.character()
recon_tree$tip.label <- sprintf("%s_%s", tmp_tip_labs, seq_date_strs)

seqs <- simSeq(
  recon_tree,
  l = seq_length,
  rate = seq_rate
)
write.phyDat(seqs, samples_fasta, format = "fasta")

## We record some of the summary statistics of the tree because they
## are useful as ground truth later when we want to compare these to
## the estimated values.
recon_tree_summary <- list(
  num_tips = length(recon_tree$tip.label),
  tree_height = max(node.depth.edgelength(recon_tree)),
  tree_length = sum(recon_tree$edge.length),
  fwd_time_first_seq = min(filter(sim_data, psi == 1)$datetime),
  fwd_time_last_seq = min(filter(sim_data, psi == max(psi))$datetime),
  fwd_time_tmrca =
    min(filter(sim_data, psi == max(psi))$datetime) -
    max(node.depth.edgelength(recon_tree))
)
jsonlite::write_json(x = recon_tree_summary,
                     path = recon_tree_stats_json,
                     auto_unbox = TRUE,
                     pretty = TRUE)

## _____________________________________________________________________________

occ_df <-
  data.frame(datetime = sim_data$datetime,
             cum_occ = sim_data$omega) |>
  mutate(inst_occ = c(0, diff(cum_occ)),
         date = floor_date(datetime, "day"))

agg_occ_tbl <-
  occ_df |>
  filter(inst_occ == 1) |>
  pluck("date") |>
  table()
agg_df <- data.frame(
  date = as.Date(names(agg_occ_tbl)),
  num_occ = as.integer(agg_occ_tbl)
)

padding_df <- data.frame(
  date = sim_datetime_0 + days(0:(sim_duration - 1)),
  empty_obs = 0
)

filled_agg_df <-
  full_join(x = padding_df, y = agg_df, by = "date") |>
  mutate(size = ifelse(is.na(num_occ), empty_obs, num_occ)) |>
  select(date, size) |>
  filter(date >= sim_surv_start)

write.table(x = filled_agg_df,
            file = agg_occ_csv,
            sep = ",",
            row.names = FALSE)

gg_ts <-
  ggplot() +
  geom_point(
    data = filled_agg_df,
    mapping = aes(x = date, y = size),
    size = 1.5
  ) +
  scale_x_datetime(
    limits = range(padding_df$date)
  ) +
  scale_y_continuous(
    limits = c(0, 60)
  ) +
  geom_vline(
    xintercept = c(sim_datetime_0, sim_surv_start, sim_datetime_n)
  ) +
  labs(
    x = "Date",
    y = "Number of cases",
    title = "Epidemic time series",
    subtitle = "The number of unsequenced confirmed cases observed each day"
  ) +
  theme_bw() +
  theme(
    legend.position = c(0.2, 0.5),
    legend.background = element_rect(fill = "white", colour = "grey20"),
    legend.text = element_text(size = 10),
    axis.title = element_text(size = 13)
  )

ggsave(
  filename = occurrences_png,
  plot = gg_ts,
  ## height = 14.8, width = 21.0, # A5
  height = 10.5, width = 14.8, # A6
  ## height = 7.4, width = 10.5, # A7
  units = "cm"
)
