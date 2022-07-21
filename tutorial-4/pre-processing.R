library(ape)
suppressPackageStartupMessages(library(dplyr))
library(ggplot2)
library(jsonlite)
library(reshape2)
library(stringr)
library(xml2)
library(magrittr)
library(phangorn)
set.seed(1)

sim_json <- "tutorial-4-simulation-output.json"
sim_nexus <- "tutorial-4-simulation-output.nexus"
agg_occ_csv <- "aggregated-occurrences.csv"
samples_fasta <- "sample-sequences.fasta"
trajectory_png <- "tutorial-4-simulation-trajectory.png"
sequences_png <- "tutorial-4-sequence-counts.png"
occurrences_png <- "tutorial-4-occurrence-counts.png"

seq_length <- 100
seq_rate <- 0.01

## _____________________________________________________________________________

sim_data <- read_json(sim_json, simplifyVector = TRUE)

final_prev <- tail(sim_data$I, 1)

plot_traj_df <- data.frame(
  time = sim_data$t,
  susceptible = sim_data$S,
  infectious = sim_data$I,
  noLongerInfectious = sim_data$R[1,] + sim_data$R[2,] + sim_data$R[3,]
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

## You could use the SequenceSimulator in BEAST2 instead of using phangorn, but
## this seems to be a simpler way to get the data in a nice format.
seqs <- simSeq(
  recon_tree,
  l = seq_length,
  rate = seq_rate,
  rootseq = seq_rootseq)
write.phyDat(seqs, samples_fasta, format = "fasta")

seqs_df <- sample_times |>
  round() |>
  table() |>
  as.data.frame() |>
  rename(time = Var1, num_seq = Freq) |>
  mutate(time = as.numeric(as.character(time)))

padding_df <- data.frame(time = seq.int(max(seqs_df$time)), empty_obs = 0)
filled_seqs_df <- full_join(x = padding_df, y = seqs_df, by = "time") %>%
  mutate(size = ifelse(is.na(num_seq), empty_obs, num_seq)) %>%
  select(time, size)

gg_seqs <- ggplot() +
  geom_point(
    data = filled_seqs_df,
    mapping = aes(x = time, y = size)
  ) +
  labs(
    x = "Day",
    y = "Number of sequences",
    title = "Sequences collected",
    subtitle = "The number of sequences collected each day"
  ) +
  theme_classic()

ggsave(
  filename = sequences_png,
  plot = gg_seqs,
  height = 10.5, width = 14.8,
  units = "cm"
)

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
