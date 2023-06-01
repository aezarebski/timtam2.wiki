#' Tutorial 2
#' ==========
#'
#' This script generates the example data for use in the second
#' tutorial. In particular, this is a simple constant rate
#' birth-death-sampling model with time series data where the
#' observation times are given as calendar dates rather than times. It
#' was derived from the analogous script in the first tutorial.
#'
#' Usage
#' -----
#'
#' $ Rscript pre-processing.R
#'
library(ape)
suppressPackageStartupMessages(library(dplyr))
library(ggplot2)
library(jsonlite)
library(phangorn)
suppressPackageStartupMessages(library(purrr))
library(reshape2)
library(stringr)
library(xml2)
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

sim_traj <- "simulation-output.traj"
sim_nexus <- "simulation-output.nexus"
agg_occ_csv <- "aggregated-occurrences.csv"
samples_fasta <- "sample-sequences.fasta"
trajectory_png <- "tutorial-2-simulation-trajectory.png"
occurrences_png <- "tutorial-2-occurrence-time-series.png"
seq_length <- 1000
seq_rate <- 1e-3

START_DATE <- as.Date("2023-05-27")
fwd_time_to_date_str <- function(ts) {
  format(START_DATE + floor(ts))
}

## ___________________________________________________________________

make_record <- function(x) {
  x |>
    as.numeric() |>
    as.list() |>
    set_names(c("t", "W", "X", "Y", "Z")) |>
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


gg_traj <-
  ggplot() +
  geom_line(
    data = plot_traj_df,
    mapping = aes(x = time,
                  y = value,
                  linetype = variable)
  ) +
  scale_linetype_manual(
    values = c(1,2),
    breaks = c("infectious", "noLongerInfectious"),
    labels = c("Infectious", "No longer infectious")
  ) +
  labs(
    x = "Time (days)",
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
    legend.position = c(0.2, 0.75)
  )

ggsave(filename = trajectory_png,
       plot = gg_traj,
       height = 10.5, width = 14.8,
       units = "cm")

## ___________________________________________________________________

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
## We label the tips with their calendar dates so that this is what
## appears in the FASTA output.
recon_tree$tip.label <- sprintf("%s_%s",
                                tmp_tip_labs,
                                fwd_time_to_date_str(fwd_times))

seqs <- simSeq(
  recon_tree,
  l = seq_length,
  rate = seq_rate
)
write.phyDat(seqs, samples_fasta, format = "fasta")

## ___________________________________________________________________

occ_df <- data.frame(t = sim_data$t, cum_occ = sim_data$Z)
occ_df$inst_occ <- c(0, diff(occ_df$cum_occ))
## The following line computes the daily number of cases, this relies on a
## resolution of one unit of time!
agg_occs <- table(ceiling(occ_df[occ_df$inst_occ == 1, ]$t))
agg_df <- data.frame(
  time = as.integer(names(agg_occs)),
  num_occ = as.integer(agg_occs)
)

padding_df <- data.frame(time = seq.int(max(agg_df$time)),
                         empty_obs = 0)
## We replace the times with the calendar dates so that this is what
## appears in the output CSV. The subtraction of a small amount of
## time is to avoid any potential rounding issues since the conversion
## requires rounding down the times and we want to make sure this
## happens uniformly across the times..
filled_agg_df <- full_join(x = padding_df, y = agg_df, by = "time") |>
  mutate(size = ifelse(is.na(num_occ), empty_obs, num_occ)) |>
  mutate(date = fwd_time_to_date_str(time - 1e-10)) |>
  select(date, size)

write.table(x = filled_agg_df,
            file = agg_occ_csv,
            sep = ",",
            row.names = FALSE)

gg_ts <-
  ggplot() +
  geom_point(
    data = filled_agg_df,
    mapping = aes(x = as.Date(date), y = size)
  ) +
  labs(
    x = NULL,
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
