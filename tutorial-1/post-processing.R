suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(purrr))
library(reshape2)
library(ggplot2)
suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(magrittr))
library(stringr)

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
  white = "#ffffff",
  truth = list(dark = "#d73027", light = "#fee090"),
  estimate = list(dark = "#4575b4", light = "#e0f3f8")
)

timtam_log <- "timtam.log"
params_png <- "tutorial-1-marginals.png"
prev_png <- "tutorial-1-prevalence.png"
sim_traj <- "tutorial-1-simulation-output.traj"
num_to_burn <- 100
true_death_rate <- 0.046
true_sampling_rate <- 0.008
true_occ_rate <- 0.046
true_birth_rate <- 0.185
true_r_naught <-
  true_birth_rate / (true_death_rate + true_sampling_rate + true_occ_rate)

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


true_final_prev <- tail(sim_data$X, 1)

## Make a figure showing what the posterior distribution of the reproduction
## number looks like. We use the version of the R0 described on the Parameters
## wiki page.

timtam_post <- timtam_log %>%
  read_beast2_log(burn = num_to_burn) %>%
  mutate(
    omega_hat = 2 * TTNuProb /(1.0 * (2 - TTNuProb)),
    r0 = TTBirthRate / (TTSamplingRate + true_death_rate + omega_hat),
  ) %>%
  select(r0) %>%
  melt(id.vars = c())

## It is a bit messy, but the following fill the histogram bars based on whether
## the value is in the 95% HPD set.
r0_hppb <- quantile(timtam_post$value, probs = c(0.025, 0.975))
r0_value_range <- range(timtam_post$value)
r0_binwidth <- 0.02
r0_bin_breaks <-
  ggplot2:::bin_breaks_width(r0_value_range, width = r0_binwidth)$breaks %>%
                                                                tail(-1)
r0_fill_hex <- ifelse(
  r0_hppb[1] < r0_bin_breaks & r0_bin_breaks < r0_hppb[2],
  my_colours$estimate$light,
  my_colours$white
)

params_fig <- ggplot() +
  geom_histogram(
    data = timtam_post,
    mapping = aes(
      x = value,
      y = after_stat(density)),
    binwidth = r0_binwidth, fill = r0_fill_hex,
    colour = my_colours$estimate$dark
  ) +
  geom_vline(
    xintercept = true_r_naught,
    colour = my_colours$truth$dark,
    linewidth = 1.5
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

tmp <- prev_df <- timtam_log |>
  read_beast2_log(burn = num_to_burn)

if (is.element("TTHistorySizes", names(tmp))) {
  prev_df <- timtam_log |>
    read_beast2_log(burn = num_to_burn) |>
    select(Sample, TTHistorySizes) |>
    rename(sample = Sample, prevalence = TTHistorySizes)

  prev_est_bounds <- quantile(prev_df$prevalence, probs = c(0.025, 0.975))
  prev_range <- range(prev_df$prevalence)
  prev_binwidth <- 100
  prev_bin_breaks <-
    head(ggplot2:::bin_breaks_width(prev_range, width = prev_binwidth)$breaks, -1)
  prev_fill_hex <-
    ifelse(
      prev_est_bounds[1] < prev_bin_breaks & prev_bin_breaks < prev_est_bounds[2],
      my_colours$estimate$light,
      my_colours$white
    )

  prev_fig <- ggplot() +
    geom_histogram(
      data = prev_df,
      mapping = aes(x = prevalence, y = after_stat(density)),
      binwidth = prev_binwidth,
      fill = prev_fill_hex,
      colour = my_colours$estimate$dark
    ) +
    geom_vline(
      xintercept = true_final_prev,
      linetype = "solid",
      colour = my_colours$truth$dark,
      linewidth = 1.5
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
}
