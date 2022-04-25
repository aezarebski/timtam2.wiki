library(ggplot2)
library(dplyr)

read_beast2_log <- function(filename) {
  read.csv(filename, sep = "\t", comment.char = "#")
}

log_file <- "sample-sequences.log"

mcmc_df <- read_beast2_log(log_file)

death_rate <- 0.046
sampling_rate <- 0.008
occurrence_rate <- 0.046
true_birth_rate <- 0.185
true_prevalence <- 239

mcmc_df <- log_file |>
  read_beast2_log() |>
  mutate(
    r_naught = birthRate.ample.sequences / (death_rate + sampling_rate + occurrence_rate),
    prev_nb_mean = TimTam.equences.prevalence.mean,
    prev_nb_size = ((TimTam.equences.prevalence.mean ^ 2) /
                    (TimTam.equences.prevalence.variance - TimTam.equences.prevalence.mean))
  ) |>
  select(r_naught, prev_nb_mean, prev_nb_size)

prev_df <- data.frame(
  prevalence = rnbinom(
    n = nrow(mcmc_df),
    mu = mcmc_df$prev_nb_mean,
    size = mcmc_df$prev_nb_size
  )
)

repro_gg <- ggplot() +
  geom_histogram(
    data = mcmc_df,
    mapping = aes(x = r_naught, y = ..density..),
    bins = 20
  ) +
  geom_vline(xintercept = true_birth_rate / (death_rate + sampling_rate + occurrence_rate))

ggsave(filename = "tutorial-2-reproduction-number.png",
       plot = repro_gg,
       height = 10.5, width = 14.8,
       units = "cm")

prev_gg <- ggplot() +
  geom_histogram(
    data = prev_df,
    mapping = aes(x = prevalence, y = ..density..),
    bins = 20
  ) +
  geom_vline(xintercept = true_prevalence)

ggsave(filename = "tutorial-2-prevalence.png",
       plot = prev_gg,
       height = 10.5, width = 14.8,
       units = "cm")
