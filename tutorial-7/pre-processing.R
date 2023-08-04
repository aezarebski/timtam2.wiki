library(ape)
suppressPackageStartupMessages(library(dplyr))
library(ggplot2)
library(jsonlite)
library(phangorn)
suppressPackageStartupMessages(library(purrr))
library(reshape2)
library(stringr)
library(xml2)
library(timtamslamR)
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

sim_traj <- "tutorial-7-simulation-output.traj"
sim_nexus <- "tutorial-7-simulation-output.nexus"
agg_occ_csv <- "aggregated-occurrences.csv"
samples_fasta <- "sample-sequences.fasta"
trajectory_png <- "tutorial-7-simulation-trajectory.png"
occurrences_png <- "tutorial-7-occurrence-time-series.png"
seq_length <- 1000
seq_rate <- 1e-3
sim_duration <- 70.0

## _____________________________________________________________________________

make_record <- function(x) {
  x |>
    as.numeric() |>
    as.list() |>
    set_names(c("t", "W", "X", "Y", "Z")) |>
    as.data.frame()
}

if (!file.exists(sim_traj)) {
  stop(
    paste0(
      "The file `",
      sim_traj,
      "` does not exist. Please run the simulation ",
      "before running this script."
    )
  )
}

sim_data <- sim_traj |>
  readLines() |>
  pluck(2) |>
  str_split("\t") |>
  unlist() |>
  pluck(2) |>
  str_split(";") |>
  unlist() |>
  str_replace_all("[tWXYZ]=", "") |>
  str_split(":") |>
  map(make_record) |>
  bind_rows()


final_prev <- tail(sim_data$X, 1)

plot_traj_df <- data.frame(
  time = sim_data$t,
  infectious = sim_data$X,
  noLongerInfectious = sim_data$W + sim_data$Y + sim_data$Z
) %>% melt(id.vars = "time")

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
      final_prev
    )
  ) +
  theme_bw() +
  theme(
    legend.position = c(0.2, 0.75),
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
  if (sim_data[ix, "Y"] > sim_data[ix - 1, "Y"]) {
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

## _____________________________________________________________________________

occ_df <- data.frame(t = sim_data$t, cum_occ = sim_data$Z)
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

## _____________________________________________________________________________

## NOTE that because there are already times attached to the sequences
## there isn't much to be gained from using timtamslamR to get the
## present time so we will do it by hand here.
seqs <- read.FASTA()
seq_times <-
  "sample-sequences.fasta" |>
  read.FASTA() |>
  seqs |>
  names() |>
  str_extract("[0-9.]+$") |>
  as.numeric()
days <- seq_times |> floor()
present_day <- max(days)
curr_day_mask <- days == present_day
present_hours <- (max(seq_times[curr_day_mask]) - present_day) * 24
present_val <-
  list(
    date = as.Date("2023-04-05"),
    day_number = present_day,
    hours = present_hours
  )

time_series <- read.csv("aggregated-occurrences.csv")
time_series$bwd_times <-
  (present_val$day_number + (present_val$hours / 24)) - time_series$time
write.table(x = time_series,
            file = "aggregated-occurrences-new-times.csv",
            sep = ",",
            row.names = FALSE)

sink("disaster-strings.txt")
print("Here are the disaster sizes:\n")
paste(time_series$size, sep = "", collapse = " ")
print("Here are the backward-times of the disasters:\n")
paste(time_series$bwd_times, sep = "", collapse = " ")
sink()
