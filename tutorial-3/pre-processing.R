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

## _____________________________________________________________________________

#' Find the first matching node and return the named attribute
#'
#' @param x the XML document
#' @param xp the xpath
#' @param the attribute
#' @param as_numeric boolean for casting to numeric (default is FALSE)
#'
xml_find_attr <- function(x, xp, attr, as_numeric=FALSE) {
  a <- xml_attr(xml_find_first(x, xpath = xp), attr)
  if (!as_numeric) {
    a
  } else {
    as.numeric(a)
  }
}

## _____________________________________________________________________________

config <- read_xml("config.xml")
plot_output <- attributes(as_list(config)$properties$files$figures)
master_xml <- xml_find_attr(config, "//files/epidemic", "masterXml")
plot_data <- list(
  trajectories = NULL,
  rEffective = NULL,
  tempest = NULL
)
output_files <- list(
  fasta = xml_find_attr(config, "//files/genetic", "sequences"),
  time_series = xml_find_attr(config, "//files/epidemic", "timeSeries")
)

seq_length <- xml_find_attr(
  config,
  "//parameters/genetic",
  "sequenceLength",
  TRUE
)
seq_rate <- xml_find_attr(config, "//parameters/genetic", "substitutionRate", TRUE)
## The easiest way to have access to the root sequence in the simulation is to
## specify it, so we simulate one here.
seq_rootseq <- sample(c("a", "c", "t", "g"), size = seq_length, replace = TRUE)

## _____________________________________________________________________________

master_node <- read_xml(master_xml)
sim_json <- xml_find_attr(
  master_node,
  "//output[@spec='JsonOutput']",
  "fileName"
)
sim_inf_rate <- xml_find_attr(
  master_node,
  "//reaction[@reactionName='Infection']",
  "rate",
  as_numeric = TRUE
)
sim_net_rem_rate <- map(
  .x = c("Recovery", "Sampling", "Occurrence"),
  .f = \(r) {
    xp <- sprintf("//reaction[@reactionName='%s']", r)
    xml_find_attr(master_node, xp, "rate", TRUE)
  }
) |> as_vector() |> sum()
sim_data <- read_json(sim_json, simplifyVector = TRUE)
sim_r_eff <- sim_data$S * sim_inf_rate / sim_net_rem_rate

plot_traj_df <- data.frame(
  time = sim_data$t,
  susceptible = sim_data$S,
  infectious = sim_data$I,
  removed = sim_data$R[1,],
  sampled = sim_data$R[2,],
  occurrence = sim_data$R[3,]
) |> melt(id.vars = "time")

plot_data$trajectories <- plot_traj_df

gg_traj <- ggplot() +
  geom_line(
    data = plot_traj_df,
    mapping = aes(x = time, y = value, colour = variable)
  ) +
  labs(x = NULL, y = NULL, colour = NULL)

ggsave(filename = plot_output$trajectories,
       plot = gg_traj,
       height = 10.5, width = 14.8,
       units = "cm")

plot_r_eff_df <- data.frame(
  time = sim_data$t,
  r_eff = sim_r_eff
)

plot_data$rEffective = plot_r_eff_df

gg_r_eff <- ggplot() +
  geom_line(
    data = plot_r_eff_df,
    mapping = aes(x = time, y = r_eff)
  ) +
  geom_hline(
    yintercept = 1.0,
    linetype = "dashed"
  ) +
  labs(x = "Time", y = "R-effective")

ggsave(filename = plot_output$rEffective,
       plot = gg_r_eff,
       height = 10.5, width = 14.8,
       units = "cm")

write_json(x = plot_data, path = plot_output$plotData, auto_unbox = T)

## _____________________________________________________________________________
sim_nexus <- xml_find_attr(
  master_node,
  "//output[@spec='NexusOutput']",
  "fileName"
)

nexus_lines <- readLines(sim_nexus)
transmission_tree <- read.nexus(sim_nexus)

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
write.phyDat(seqs, output_files$fasta, format = "fasta")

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

tempest_df <- data.frame(
  node_depths = head(node.depth.edgelength(demo_nj_pruned), num_samples),
  sample_times = sample_times
)
plot_data$tempest <- tempest_df
gg_tempest <- ggplot(tempest_df, aes(x = sample_times, y = node_depths)) +
  geom_point() +
  geom_smooth(method = "lm", formula = "y ~ x", fullrange = TRUE, se = FALSE) +
  xlim(c(0 - max(tempest_df$sample_times) * 0.05,
         max(tempest_df$sample_times) * 1.05)) +
  ylim(c(0 - max(tempest_df$node_depths) * 0.05,
         max(tempest_df$node_depths) * 1.05)) +
  labs(x = "Sampling time", y = "Root-to-tip length")
ggsave(filename = plot_output$tempest,
       plot = gg_tempest,
       height = 10.5, width = 14.8,
       units = "cm")

occ_df <- data.frame(t = sim_data$t, cum_occ = sim_data$R[3,])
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
            file = output_files$time_series,
            sep = ",",
            row.names = FALSE)
