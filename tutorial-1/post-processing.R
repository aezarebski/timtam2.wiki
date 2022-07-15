suppressPackageStartupMessages(library(dplyr))
library(reshape2)
library(ggplot2)
library(magrittr)

read_beast2_log <- function(filename, burn=0) {
  y <- read.csv(filename, sep = "\t", comment.char = "#")
  return(tail(y, nrow(y) - burn))
}

timtam_log <- "sample-sequences.log"
params_png <- "tutorial-1-marginals.png"
prev_png <- "tutorial-1-prevalence.png"
num_to_burn <- 100
true_death_rate <- 0.046
true_occ_rate <- 0.046

## Make a figure showing what the posterior distribution of the reproduction
## number looks like.

timtam_post <- timtam_log %>%
  read_beast2_log(burn = num_to_burn) %>%
  mutate(
    r0 = birthRate / (samplingRate + true_death_rate + nuProb)
  ) %>%
  select(r0) %>%
  melt(id.vars = c())

params_fig <- ggplot() +
  geom_histogram(
    data = timtam_post,
    mapping = aes(x = value, y = ..density..),
    bins = 20
  ) +
  geom_vline(xintercept = 1.85) +
  labs(x = "Reproduction number", y = "Posterior density") +
  theme_classic()

ggsave(filename = params_png,
       plot = params_fig,
       height = 10.5, width = 14.8,
       units = "cm")

## Make a figure showing what the posterior distribution of the prevalence looks
## like.

prev_helper <- timtam_log %>%
  read_beast2_log(burn = num_to_burn) %>%
  mutate(
    prev_nb_mean = TimTam.prevalence.mean,
    prev_nb_size = ((TimTam.prevalence.mean ^ 2) /
                    (TimTam.prevalence.variance - TimTam.prevalence.mean))
  )

prev_df <- data.frame(
  sample = prev_helper$Sample,
  prevalence = rnbinom(
    n = nrow(prev_helper),
    mu = prev_helper$prev_nb_mean,
    size = prev_helper$prev_nb_size
  )
)

prev_fig <- ggplot() +
  geom_histogram(
    data = prev_df,
    mapping = aes(x = prevalence, y = ..density..),
    bins = 20
  ) +
  labs(x = "Final prevalence of infection", y = "Posterior density") +
  theme_classic()

ggsave(filename = prev_png,
       plot = prev_fig,
       height = 10.5, width = 14.8,
       units = "cm")
