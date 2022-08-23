suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(purrr))
library(reshape2)
library(ggplot2)
library(jsonlite)
library(magrittr)

read_beast2_log <- function(filename, burn = 0, take_last = NA) {
  y <- read.csv(filename, sep = "\t", comment.char = "#")
  if (is.na(take_last) & burn >= 0) {
    return(tail(y, nrow(y) - burn))
  } else if (!is.na(take_last) & burn == 0) {
    return(tail(y, take_last))
  } else {
    stop("Unsupported arguments given to read_beast2_log.")
  }
}

## Define some hex codes to use as a colour scheme. These are from
## \code{https://colorbrewer2.org/?type=diverging&scheme=RdYlBu&n=7}
my_colours <- list(
  truth = list(dark = "#d73027", light = "#fee090"),
  estimate = list(dark = "#4575b4", light = "#e0f3f8")
)

timtam_log <- "sample-sequences.log"
params_png <- "tutorial-6-marginals.png"
prev_png <- "tutorial-6-prevalence.png"
simulation_data_json <- "tutorial-6-simulation-output.json"
num_to_burn <- 100
true_death_rate <- 0.046
true_sampling_rate <- 0.008
true_occ_rate <- 0.046
true_birth_rate <- 0.185
true_r_naught <-
  true_birth_rate / (true_death_rate + true_sampling_rate + true_occ_rate)
true_final_prev <-
  simulation_data_json %>%
  read_json() %>%
  pluck("X") %>%
  unlist() %>%
  tail(1)
known_sigma <- true_death_rate + true_sampling_rate

## Make a figure showing what the posterior distribution of the reproduction
## number looks like. We use the version of the R0 described on the Parameters
## wiki page which requires an additional step to compute R0 correctly for this
## context.

timtam_post <- timtam_log %>%
  read_beast2_log(burn = num_to_burn) %>%
  mutate(
    birth_rate = r0 * known_sigma,
    omega_tilde = 2 * nuProb / (1.0 * (2 - nuProb)),
    r0 = birth_rate / (known_sigma + omega_tilde)
  ) %>%
  select(r0) %>%
  melt(id.vars = c())

params_fig <- ggplot() +
  geom_histogram(
    data = timtam_post,
    mapping = aes(x = value, y = ..density..),
    bins = 30,
    colour = my_colours$estimate$dark,
    fill = my_colours$estimate$light
  ) +
  geom_vline(
    xintercept = true_r_naught,
    colour = my_colours$truth$dark,
    size = 1.5
  ) +
  labs(
    x = "Reproduction number",
    y = "Posterior density",
    title = "Estimated effective reproduction number"
  ) +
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
    bins = 20,
    colour = my_colours$estimate$dark,
    fill = my_colours$estimate$light
  ) +
  geom_vline(
    xintercept = true_final_prev,
    linetype = "solid",
    colour = my_colours$truth$dark,
    size = 1.5
  ) +
  labs(
    x = "Prevalence",
    y = "Posterior density",
    title = "Prevalence estimate",
    subtitle = "Prevalence of infection estimate and true value"
  ) +
  theme_classic()

ggsave(filename = prev_png,
       plot = prev_fig,
       height = 10.5, width = 14.8,
       units = "cm")
