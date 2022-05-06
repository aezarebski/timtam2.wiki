suppressPackageStartupMessages(library(dplyr))
library(reshape2)
library(ggplot2)
library(magrittr)
suppressPackageStartupMessages(library(purrr))
suppressPackageStartupMessages(library(jsonlite))
library(xml2)

timtam_xml <- "timtam-analysis.xml"
master_xml <- "simulation.xml"
timtam_log <- "timtam-posterior-samples.log"
num_to_burn <- 50
plot_data_json <- "tutorial-2-plot-data.json"
plot_data <- read_json(plot_data_json)
params_png <- "tutorial-2-marginals.png"
r0_png <- "tutorial-2-r-naught.png"
prev_png <- "tutorial-2-prevalence.png"

read_rate <- function(reaction_name) {
  master_xml |>
    read_xml() |>
    xml_find_first(xpath = sprintf("//reaction[@reactionName='%s']", reaction_name)) |>
    xml_attr("rate") |>
    as.numeric()
}
warning("the infection rate and times are hard coded.")
true_birth_rate_1 <- 0.185
true_birth_rate_2 <- 0.100
true_sampling_rate <- read_rate("sampling")
true_death_rate <- read_rate("death")
true_occ_rate <- read_rate("occurrence")

read_beast2_log <- function(filename, burn=0) {
  y <- read.csv(filename, sep = "\t", comment.char = "#")
  return(tail(y, nrow(y) - burn))
}

timtam_post_wide <- timtam_log |>
  read_beast2_log(burn = num_to_burn) |>
  rename(
    birth_rate_1 = birthRate.1,
    birth_rate_2 = birthRate.2,
    sampling_rate = samplingRate,
    nu_prob = nuProb
  ) |>
  select(birth_rate_1, birth_rate_2, sampling_rate, nu_prob)

timtam_post_long <- timtam_post_wide |>
  melt(id.vars = c()) |>
  mutate(variable = as.character(variable))

true_params <- data.frame(
  variable = c("birth_rate_1", "birth_rate_2", "sampling_rate", "nu_prob"),
  value = c(true_birth_rate_1, true_birth_rate_2, true_sampling_rate, true_occ_rate)
)

params_fig <- ggplot() +
  geom_histogram(
    data = timtam_post_long,
    mapping = aes(x = value, y = ..density..),
    bins = 20
  ) +
  geom_vline(
    data = true_params,
    mapping = aes(xintercept = value)
  ) +
  facet_wrap(~ variable, scales = "free") +
  labs(x = NULL, y = "Posterior density")

ggsave(filename = params_png,
       plot = params_fig,
       height = 10.5, width = 14.8,
       units = "cm")

plot_data$posterior_marginals <- list(data = timtam_post_long)

r0_df_wide <- timtam_post_wide |>
  mutate(
    r0_1 = birth_rate_1 / (sampling_rate + nu_prob + true_death_rate),
    r0_2 = birth_rate_2 / (sampling_rate + nu_prob + true_death_rate)
  ) |> select(r0_1, r0_2)
r0_df_long <- r0_df_wide |>
  melt(id.vars = c()) |>
  mutate(variable = as.character(variable))

r0_truth <- data.frame(variable = c("r0_1", "r0_2"),
                       value = c(1.85, 1.00))
r0_fig <- ggplot() +
  geom_histogram(
    data = r0_df_long,
    mapping = aes(x = value, y = ..density..),
    bins = 20
  ) +
  geom_vline(
    data = r0_truth,
    mapping = aes(xintercept = value)
  ) +
  facet_wrap(~ variable, scales = "free") +
  labs(x = NULL, y = "Posterior density")

ggsave(
  filename = r0_png,
  plot = r0_fig,
  height = 10.5, width = 14.8,
  units = "cm"
)

plot_data$r0_samples <- list(data = r0_df_long)


true_final_prev <- tail(as_vector(read_json("simulation-output.json")$X), 1)

prev_helper <- timtam_log |>
  read_beast2_log(burn = num_to_burn) |>
  mutate(
    prev_nb_mean = treePrior..t0.sequences.prevalence.mean,
    prev_nb_size = ((treePrior..t0.sequences.prevalence.mean ^ 2) /
                    (treePrior..t0.sequences.prevalence.variance - treePrior..t0.sequences.prevalence.mean))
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
  geom_vline(xintercept = true_final_prev) +
  labs(x = "Final prevalence of infection", y = "Posterior density")

ggsave(filename = prev_png,
       plot = prev_fig,
       height = 10.5, width = 14.8,
       units = "cm")

plot_data$posterior_prevalence <- list(data = prev_df)

jsonlite::write_json(
            x = plot_data,
            path = plot_data_json,
            auto_unbox = T
          )
