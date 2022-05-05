suppressPackageStartupMessages(library(dplyr))
library(reshape2)
library(ggplot2)
library(magrittr)
suppressPackageStartupMessages(library(purrr))
suppressPackageStartupMessages(library(jsonlite))
library(xml2)

rates_output_file <- "bdsky-rates-with-data.xml"
timtam_with_ts_output_file <- "timtam-with-data-and-time-series.xml"
master_xml <- "birth-death-sampling.xml"
bdsky_log <- "bdsky-rates.log"
timtam_log <- "timtam-with-ts.log"
num_to_burn <- 1000
plot_data_json_output <- "tutorial-1-plot-data.json"
plot_data <- list()
params_png <- "tutorial-1-marginals.png"
prev_png <- "tutorial-1-prevalence.png"

true_death_rate <- master_xml |>
  read_xml() |>
  xml_find_first(xpath = "//reaction[@reactionName='death']") |>
  xml_attr("rate") |> as.numeric()
true_occ_rate <- master_xml |>
  read_xml() |>
  xml_find_first(xpath = "//reaction[@reactionName='occurrence']") |>
  xml_attr("rate") |> as.numeric()

read_beast2_log <- function(filename, burn=0) {
  y <- read.csv(filename, sep = "\t", comment.char = "#")
  return(tail(y, nrow(y) - burn))
}

bdsky_post <- bdsky_log |>
  read_beast2_log(burn = num_to_burn) |>
  mutate(
    r0 = birthRate / (samplingRate + true_death_rate + true_occ_rate),
    model = "bdsky"
  ) |>
  select(r0, model) |>
  melt(id.vars = c("model"))

timtam_post <- timtam_log |>
  read_beast2_log(burn = num_to_burn) |>
  mutate(
    r0 = birthRate / (samplingRate + true_death_rate + nuProb),
    model = "timtam"
  ) |>
  select(r0, model) |>
  melt(id.vars = c("model"))

plot_df <- rbind(bdsky_post, timtam_post)

params_fig <- ggplot() +
  geom_histogram(
    data = plot_df,
    mapping = aes(x = value, y = ..density..),
    bins = 20
  ) +
  geom_vline(xintercept = 1.85) +
  facet_wrap(~ model, scales = "free") +
  labs(x = "Reproduction number", y = "Posterior density")

ggsave(filename = params_png,
       plot = params_fig,
       height = 10.5, width = 14.8,
       units = "cm")

plot_data$posterior_marginals <- list(data = plot_df)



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
  labs(x = "Final prevalence of infection", y = "Posterior density")

ggsave(filename = prev_png,
       plot = prev_fig,
       height = 10.5, width = 14.8,
       units = "cm")

plot_data$posterior_prevalence <- list(data = prev_df)

jsonlite::write_json(
            x = plot_data,
            path = plot_data_json_output,
            auto_unbox = T
          )
