library(ape)
library(stringr)
library(phangorn)
library(ggplot2)
library(jsonlite)
library(reshape2)
set.seed(1)

json_input <- "bds_output.json"
nexus_input <- "bds_output.nexus"
nexus_lines <- readLines(nexus_input)
fasta_output <- "sample-sequences.fasta"


transmission_tree <- read.nexus(nexus_input)

sampling_tip_regex <- "\\d+(?=\\[\\&type=\"X\",reaction=\"sampling\"?)"
sampling_tips <-
  as.integer(str_extract_all(nexus_lines, sampling_tip_regex)[[4]])

prevalence <- length(drop.fossil(transmission_tree)$tip.label)
recon_tree <- keep.tip(phy = transmission_tree, tip = sampling_tips)

num_samples <- length(sampling_tips)
sample_times <- head(node.depth.edgelength(recon_tree), num_samples)
recon_tree$tip.label <- sprintf("%s_%f", recon_tree$tip.label, sample_times)

write.tree(phy = recon_tree, file = "bds-recon-tree.newick")

seqs <- simSeq(recon_tree, l = 1e4, rate = 1e-3)
write.phyDat(seqs, fasta_output, format = "fasta")

demo_seqs <- as.character(seqs)
simple_distances <- matrix(0, num_samples, num_samples)
rownames(simple_distances) <- recon_tree$tip.label
colnames(simple_distances) <- recon_tree$tip.label
for (ix in 1:(num_samples - 1)) {
  for (jx in ix:num_samples) {
    jac <- sum(demo_seqs[ix, ] != demo_seqs[jx,])
    simple_distances[ix, jx] <- jac
    simple_distances[jx, ix] <- jac
  }
}
demo_nj <- nj(simple_distances)
write.nexus(demo_nj, file = "bds-nj-tree.nexus")

traj_data <- read_json(json_input, simplifyVector = TRUE)
plot_df <- data.frame(
  time = traj_data$t,
  infectious = traj_data$X,
  removed = traj_data$Y,
  sampled = traj_data$Z
) |> melt(
       id.vars = "time",
       variable.name = "population",
       value.name = "size")

fig <- ggplot(plot_df, aes(x = time, y = size, colour = population)) +
  geom_line() +
  labs(x = "Time", y = NULL, colour = "Population")

ggsave(filename = "tutorial-0-trajectories.png",
       plot = fig,
       height = 10.5, width = 14.8,
       units = "cm")
