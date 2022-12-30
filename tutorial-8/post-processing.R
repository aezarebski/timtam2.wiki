suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(purrr))
suppressPackageStartupMessages(library(stringr))
library(reshape2)
library(ggplot2)
suppressPackageStartupMessages(library(cowplot))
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

timtam_log <- "timtam.log"
sim_traj <- "tutorial-8-simulation-output.traj"
params_png <- "tutorial-8-marginals.png"
prev_png <- "tutorial-8-prevalence.png"
num_to_burn <- 200
true_inf_rate <- 0.0001
true_death_rate <- 0.1
true_occ_rate <- 0.08
true_sampling_rate <- 0.02
net_removal_rate <- true_death_rate + true_occ_rate + true_sampling_rate
r0_change_times <- c(14.0, 7.0)
num_r0_changes <- length(r0_change_times)
sim_duration <- 40.0

timtam_post <- timtam_log %>%
  read_beast2_log(burn = num_to_burn) %>%
  mutate(r0_1 = TTR0.1, r0_2 = TTR0.2, r0_3 = TTR0.3)

#' ==============================================================================
#' START R_EFF SUMMARY
#'
#' Since the effective reproduction number of this process depends on the
#' realisation of the simulation, computing it is a bit fiddly, so feel free to
#' skip this part of the code on a first reading. All you need to know is that
#' we are building a dataframe that contains the effective reproduction number
#' through time based on the simulation.

make_record <- function(x) {
  x |>
    as.numeric() |>
    as.list() |>
    set_names(c("t", "R", "S", "psi", "I", "omega")) |>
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
  str_replace_all("(t|R|S|psi|I|omega)=", "") |>
  str_split(":") |>
  map(make_record) |>
  bind_rows()

sim_r_eff <- data.frame(
  time = sim_data$t,
  r_eff = sim_data$S * true_inf_rate / net_removal_rate
)
#' END R_EFF SUMMARY
#' ==============================================================================

#' ==============================================================================
#' START STEP FUNCTION SUMMARY
#'
#' Summarising the step function is a bit fiddly, so feel free to skip this part
#' of the code on a first reading. All you need to know is that we are building
#' a dataframe that contains a summary of the estimated values of the basic
#' reproduction number through time based on the parameters of the model.

#' Compute a posterior summary of the samples of a piece-wise constant function.
#'
#' @param ts the times at which there is a step.
#' @param vss the posterior samples of the value of the function at the step.
#'
step_function_cri <- function(ts, vss) {
  .ts <- c(head(ts, 1), rep(tail(head(ts, -1), -1), each = 2), tail(ts, 1))
  n <- length(.ts)
  result <- data.frame(
    t = .ts,
    lower_bound = rep(NA, n),
    median = rep(NA, n),
    upper_bound = rep(NA, n)
  )
  for (ix in seq.int(length(vss))) {
    summ <- as.numeric(quantile(x = vss[[ix]], probs = c(0.025, 0.5, 0.975)))
    .ix <- 2 * ix - 1
    result[.ix, 2:4] <- summ
    result[.ix + 1, 2:4] <- summ
  }
  return(result)
}

sf_times <- sim_duration - c(sim_duration, r0_change_times, 0.0)
eval(parse(text = paste0(c("sf_samples <- list(", paste0(sprintf("timtam_post$r0_%d", 1:(num_r0_changes + 1)), collapse = ","), ")"), collapse = "")))
estimate_cri <- step_function_cri(sf_times, sf_samples)

#' END STEP FUNCTION SUMMARY
#' ==============================================================================

gg_r_eff <-
  ggplot() +
  geom_ribbon(
    data = estimate_cri,
    mapping = aes(x = t, ymin = lower_bound, ymax = upper_bound),
    fill = my_colours$estimate$light
  ) +
  geom_line(
    data = estimate_cri,
    mapping = aes(x = t, y = median),
    colour = my_colours$estimate$dark
  ) +
  geom_line(
    data = sim_r_eff,
    mapping = aes(x = time, y = r_eff),
    colour = my_colours$truth$dark
  ) +
  labs(
    x = "Days since outbreak began",
    y = "Effective reproduction number",
    title = "Estimated effective reproduction number",
    subtitle = "The values from the SIR model and piece-wise constant estimate"
  ) +
  theme_bw()

ggsave(
  filename = params_png,
  plot = gg_r_eff,
  height = 10.5, width = 14.8,
  units = "cm"
)

## Make a figure showing what the posterior distribution of the prevalence looks
## like.

prev_helper <- timtam_log %>%
  read_beast2_log(burn = num_to_burn) %>%
  select(starts_with("TTHistory"))

## TODO This makes a hard-coded assumption about the number of times the
## prevalence is estimated. It would be better to have some way to do this in
## response to the data that was read in.
size_summary_1 <- prev_helper$TTHistorySizes.1 %>%
  quantile(probs = c(0.025, 0.5, 0.975)) %>%
  as.numeric()
size_summary_2 <- prev_helper$TTHistorySizes.2 %>%
  quantile(probs = c(0.025, 0.5, 0.975)) %>%
  as.numeric()
time_df <- data.frame(point = c("size1", "size2"), time = sim_duration - c(10.0, 0.0))

prev_df <-
  data.frame(
    size1 = size_summary_1,
    size2 = size_summary_2,
    type = c("lower", "mid", "upper")
  ) |>
  melt(id.vars = "type", variable.name = "point", value.name = "size") |>
  mutate(point = as.character(point)) |>
  full_join(time_df, by = "point") |>
  select(time, type, size) |>
  dcast(time ~ type, value.var = c("size"))

sim_prev_df <-
  data.frame(
    time = as.numeric(sim_data$t),
    num_infectious = as.numeric(sim_data$I)
  )


prev_fig <- ggplot() +
  geom_linerange(
    data = prev_df,
    mapping = aes(x = time, ymin = lower, ymax = upper),
    colour = my_colours$estimate$light,
    size = 3
  ) +
  geom_point(
    data = prev_df,
    mapping = aes(x = time, y = mid),
    colour = my_colours$estimate$dark,
    size = 2
  ) +
  geom_line(
    data = sim_prev_df,
    mapping = aes(x = time, y = num_infectious),
    colour = my_colours$truth$dark
  ) +
  labs(
    x = "Days since outbreak began",
    y = "Prevalence of infection",
    title = "Prevalence of infection",
    subtitle = "Estimates and true values from simulation"
  ) +
  theme_bw()

ggsave(
  filename = prev_png,
  plot = prev_fig,
  height = 10.5, width = 14.8,
  units = "cm"
)

#' ==============================================================================
#' START RECONSTRUCTED TREE PROPERTY ESTIMATES
#'

recon_tree_json <- "tutorial-8-recon-tree-summary.json"
if (file.exists(recon_tree_json)) {
  recon_tree_summary <- read_json(recon_tree_json)
  recon_tree_png <- "tutorial-8-recon-tree.png"

  tree_length_gg <- ggplot() +
    geom_histogram(
      data = timtam_post,
      mapping = aes(x = Tree.treeLength, y = ..density..),
      fill = my_colours$estimate$light
    ) +
    geom_vline(
      xintercept = recon_tree_summary$tree_length,
      linetype = "dashed",
      colour = my_colours$truth$dark
    ) +
    labs(x = "Tree length", y = NULL) +
    theme_bw()

  tree_height_gg <- ggplot() +
    geom_histogram(
      data = timtam_post,
      mapping = aes(x = Tree.height, y = ..density..),
      fill = my_colours$estimate$light
    ) +
    geom_vline(
      xintercept = recon_tree_summary$tree_height,
      linetype = "dashed",
      colour = my_colours$truth$dark
    ) +
    geom_vline(
      xintercept = sim_duration,
      linetype = "solid",
      colour = my_colours$truth$dark
    ) +
    annotate(
      geom = "curve",
      xend = 40, yend = 0.2,
      x = 39, y = 0.2,
      curvature = -0.3,
      arrow = arrow(length = unit(2, "mm")),
      colour = my_colours$truth$dark
    ) +
    annotate(
      geom = "text",
      x = 39.5, y = 0.17,
      label = "Known simulation duration",
      hjust = "right",
      colour = my_colours$truth$dark,
      size = 4
    ) +
    labs(x = "Tree height", y = NULL) +
    theme_bw()

  tree_gg <- plot_grid(
    ggplot() +
      theme_bw(base_rect_size = 0) +
      labs(title = "Reconstructed tree statistics"),
    tree_length_gg,
    tree_height_gg,
    ncol = 1,
    rel_heights = c(0.1, 1.0, 1.0)
  )

  ggsave(
    filename = recon_tree_png,
    plot = tree_gg,
    height = 10.5 * 2.1, width = 14.8,
    units = "cm"
  )
} else {
  warning("Missing reconstructed tree summary so skipping final plot.")
}

#' END RECONSTRUCTED TREE PROPERTY ESTIMATES
#' ==============================================================================
