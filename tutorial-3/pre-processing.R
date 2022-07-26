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

## Define some hex codes to use as a colour scheme. These are from
## \code{https://colorbrewer2.org/?type=diverging&scheme=RdYlBu&n=7}
my_colours <- list(
  truth = list(dark = "#d73027", light = "#fee090"),
  estimate = list(dark = "#4575b4", light = "#e0f3f8")
)

sim_json <- "tutorial-3-simulation-output.json"
sim_nexus <- "tutorial-3-simulation-output.nexus"
agg_occ_csv <- "aggregated-occurrences.csv"
samples_fasta <- "sample-sequences.fasta"
trajectory_png <- "tutorial-3-simulation-trajectory.png"
occurrences_png <- "tutorial-3-occurrence-time-series.png"
seq_length <- 1000
seq_rate <- 1e-3

## _____________________________________________________________________________

sim_data <- read_json(sim_json, simplifyVector = TRUE)

final_prev <- tail(sim_data$I, 1)

plot_traj_df <- data.frame(
  time = sim_data$t,
  susceptible = sim_data$S,
  infectious = sim_data$I,
  noLongerInfectious = sim_data$R[1, ] + sim_data$R[2, ] + sim_data$R[3, ]
) %>% melt(id.vars = "time")

gg_traj <- ggplot() +
  geom_line(
    data = plot_traj_df,
    mapping = aes(x = time, y = value, colour = variable)
  ) +
  annotate(
    "text",
    x = tail(sim_data$t, 1) - 5, y = final_prev - 100,
    label = sprintf("%d infectious", final_prev)
  ) +
  labs(
    x = "Day",
    y = "Number of people",
    colour = NULL,
    title = "Epidemic simulation",
    subtitle = "SIR model in a homogeneously mixing population"
  ) +
  theme_classic() +
  theme(
    legend.position = c(0.2, 0.5)
  )

ggsave(filename = trajectory_png,
       plot = gg_traj,
       height = 10.5, width = 14.8,
       units = "cm")

## _____________________________________________________________________________

nexus_lines <- readLines(sim_nexus)
transmission_tree <- read.nexus(sim_nexus)

seq_rootseq <- sample(c("a", "c", "t", "g"), size = seq_length, replace = TRUE)

## There does not seem to be a nice way to read the meta data out of a Nexus
## file, so extracting it with a regex seems to be the simplest approach.
sampling_tip_regex <-
  "(\\d+)\\[\\&type=\"I\",reaction=\"Sampling\",time=([0-9.]+)\\]"
sample_ixs_and_times <- str_match_all(nexus_lines, sampling_tip_regex)[[4]]
sample_tips <- as.integer(sample_ixs_and_times[, 2])
sample_times <- as.numeric(sample_ixs_and_times[, 3])
num_samples <- length(sample_tips)

recon_tree <- keep.tip(phy = transmission_tree, tip = sample_tips)
recon_tree$tip.label <- sprintf("%s_%f", recon_tree$tip.label, sample_times)

seqs <- simSeq(
  recon_tree,
  l = seq_length,
  rate = seq_rate,
  rootseq = seq_rootseq)
write.phyDat(seqs, samples_fasta, format = "fasta")

## _____________________________________________________________________________

occ_df <- data.frame(t = sim_data$t, cum_occ = sim_data$R[3,])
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
  theme_classic()

ggsave(
  filename = occurrences_png,
  plot = gg_ts,
  height = 10.5, width = 14.8,
  units = "cm"
)
