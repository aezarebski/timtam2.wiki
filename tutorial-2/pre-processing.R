library(ape)
suppressPackageStartupMessages(library(dplyr))
library(stringr)
library(phangorn)
library(ggplot2)
library(jsonlite)
library(reshape2)
library(xml2)
set.seed(1)

master_xml <- "simulation.xml"
json_input <- "simulation-output.json"
nexus_input <- "simulation-output.nexus"
nexus_lines <- readLines(nexus_input)
fasta_output <- "tutorial-2-sample-sequences.fasta"
## newick_output <- "bds-recon-tree.newick"
## nexus_output <- "bds-nj-tree.nexus"
trajectory_fig_output <- "tutorial-2-trajectories.png"
tempest_fig_output <- "tutorial-2-tempest.png"
time_series_csv_output <- "tutorial-2-aggregated-occurrences.csv"
time_series_fig_output <- "tutorial-2-aggregated-occurrences.png"
plot_data_json_output <- "tutorial-2-plot-data.json"
plot_data <- list()

seq_length <- 1e4
seq_rate <- 1e-3 / 365 # out unit of time is days.
seq_rootseq <- sample(c("a", "c", "t", "g"), size = seq_length, replace = TRUE)

transmission_tree <- read.nexus(nexus_input)

sampling_tip_regex <-
  "(\\d+)\\[\\&type=\"X\",reaction=\"sampling\",time=([0-9.]+)\\]"
sample_ixs_and_times <- str_match_all(nexus_lines, sampling_tip_regex)[[4]]
sample_tips <- as.integer(sample_ixs_and_times[, 2])
sample_times <- as.numeric(sample_ixs_and_times[, 3])
num_samples <- length(sample_tips)

recon_tree <- keep.tip(phy = transmission_tree, tip = sample_tips)
recon_tree$tip.label <- sprintf("%s_%f", recon_tree$tip.label, sample_times)

## write.tree(phy = recon_tree, file = newick_output)

seqs <- simSeq(
  recon_tree,
  l = seq_length,
  rate = seq_rate,
  rootseq = seq_rootseq)
write.phyDat(seqs, fasta_output, format = "fasta")

demo_seqs <- as.character(seqs)
root_mask <- as.logical(rbinom(n = seq_length, size = 1, prob = 0.01))
outgroup_seq <- seq_rootseq
outgroup_seq[root_mask] <- "a"
demo_seqs <- rbind(as.character(seqs), outgroup_seq)
simple_distances <- matrix(0, num_samples + 1, num_samples + 1)
rownames(simple_distances) <- c(recon_tree$tip.label, "outgroup")
colnames(simple_distances) <- c(recon_tree$tip.label, "outgroup")
for (ix in 1:num_samples) {
  for (jx in ix:(num_samples + 1)) {
    jac <- sum(demo_seqs[ix, ] != demo_seqs[jx, ])
    simple_distances[ix, jx] <- jac
    simple_distances[jx, ix] <- jac
  }
}
demo_nj <- nj(simple_distances)
demo_nj_rooted <- root(
  phy = demo_nj,
  outgroup = "outgroup",
  resolve.root = TRUE)
demo_nj_pruned <- drop.tip(demo_nj_rooted, "outgroup")

## write.nexus(demo_nj_pruned, file = nexus_output)
tempest_df <- data.frame(
  node_depths = head(node.depth.edgelength(demo_nj_pruned), num_samples),
  sample_times = sample_times
)
plot_data$tempest <- list(data = tempest_df)
tempest_fig <- ggplot(tempest_df, aes(x = sample_times, y = node_depths)) +
  geom_point() +
  geom_smooth(method = "lm", formula = "y ~ x", fullrange = TRUE, se = FALSE) +
  xlim(c(0 - max(tempest_df$sample_times) * 0.05,
         max(tempest_df$sample_times) * 1.05)) +
  ylim(c(0 - max(tempest_df$node_depths) * 0.05,
         max(tempest_df$node_depths) * 1.05)) +
  labs(x = "Sampling time", y = "Root-to-tip length")
ggsave(filename = tempest_fig_output,
       plot = tempest_fig,
       height = 10.5, width = 14.8,
       units = "cm")

traj_data <- read_json(json_input, simplifyVector = TRUE)
plot_df <- data.frame(
  time = traj_data$t,
  infectious = traj_data$X,
  samples = traj_data$Y,
  occurrences = traj_data$Z
) |> melt(
       id.vars = "time",
       variable.name = "population",
       value.name = "size")

fig <- ggplot(plot_df, aes(x = time, y = size, colour = population)) +
  geom_line() +
  labs(x = "Time", y = NULL, colour = "Population")

ggsave(filename = trajectory_fig_output,
       plot = fig,
       height = 10.5, width = 14.8,
       units = "cm")

occ_df <- data.frame(t = traj_data$t, cum_occ = traj_data$Z)
occ_df$inst_occ <- c(0, diff(occ_df$cum_occ))
agg_occs <- table(ceiling(occ_df[occ_df$inst_occ == 1, ]$t))
agg_df <- data.frame(
  time = as.integer(names(agg_occs)),
  num_occ = as.integer(agg_occs)
)

padding_df <- data.frame(time = seq.int(max(agg_df$time)), empty_obs = 0)
filled_agg_df <- full_join(x = padding_df, y = agg_df, by = "time") |>
  mutate(size = ifelse(is.na(num_occ), empty_obs, num_occ)) |>
  select(time, size)

write.table(x = filled_agg_df,
            file = time_series_csv_output,
            sep = ",",
            row.names = FALSE)

master_config <- read_xml(master_xml)

read_rate <- function(rn) {
  xp <- sprintf("//reaction[@reactionName='%s']", rn)
  tmp <- master_config |>
    xml_find_first(xpath = xp) |>
    xml_attr("rate")
  if (str_detect(string = tmp, pattern = ",")) {
    stop("not implemented yet...")
  } else {
    return(as.numeric(tmp))
  }
}

exp_t <- seq(0, max(agg_df$time), length.out = 100)
## infection_rate <- read_rate("infection")
warning("the infection rate and times are hard coded.")
change_time <- 60
infection_rate <- ifelse(exp_t < change_time, 0.185, 0.100)
death_rate <- read_rate("death")
sampling_rate <- read_rate("sampling")
occurrence_rate <- read_rate("occurrence")
net_removal_rate <- death_rate + sampling_rate + occurrence_rate
exp_df <- data.frame(
  x = exp_t,
  y = ifelse(exp_t < change_time, (occurrence_rate / net_removal_rate) * exp((infection_rate - net_removal_rate) * exp_t), (occurrence_rate / net_removal_rate) * exp((infection_rate[1] - net_removal_rate) * change_time))
)
agg_fig <- ggplot() +
  geom_point(data = filled_agg_df, mapping = aes(x = time, y = size)) +
  geom_line(data = exp_df, mapping = aes(x = x, y = y)) +
  labs(x = "Time", y = "Number of occurrences")
ggsave(filename = time_series_fig_output,
       plot = agg_fig,
       height = 10.5, width = 14.8,
       units = "cm")

jsonlite::write_json(
            x = plot_data,
            path = plot_data_json_output,
            auto_unbox = T
          )
