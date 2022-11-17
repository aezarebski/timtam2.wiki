suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(purrr))
library(reshape2)
library(ggplot2)
library(jsonlite)
library(magrittr)
library(coda)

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

get_comparison_record <- function(log_fp, summary_fp) {
  post_samples <- read_beast2_log(log_fp, burn = 50) |>
    select(-Sample, -clockRate)
  if (nrow(post_samples) < 100) {
    post_samples <- read_beast2_log(log_fp, burn = 0) |>
      select(-Sample, -clockRate)
  }
  post_mcmc <- as.mcmc(post_samples)
  final_prev_ci <- post_samples |>
    pluck("TTHistorySizes") |>
    quantile(probs=c(0.025, 0.975)) |>
    as.numeric()
  sim_summary <- jsonlite::read_json(summary_fp)
  final_prev_true <- sim_summary |> pluck("final_prevalence") |> unlist()
  data.frame(
    prevalence = final_prev_true,
    prevalence_lower = final_prev_ci[1],
    prevalence_upper = final_prev_ci[2],
    min_ess = min(effectiveSize(post_mcmc)),
    log_file = log_fp
  )
}

make_prevalence_plot <- function(plot_df, prevalence_png) {
  prev_gg <- ggplot() +
    geom_abline(intercept = 0, slope = 1) +
    geom_linerange(
      data = plot_df,
      mapping = aes(
        x = prevalence,
        ymin = prevalence_lower,
        ymax = prevalence_upper)
    ) +
    labs(x = "Prevalence", y = "Estimated prevalence")

  ggsave(filename = prevalence_png,
         plot = prev_gg,
         height = 10.5, width = 14.8,
         ## A5 height = 14.8, width = 21.0,
         ## A6 height = 10.5, width = 14.8,
         ## A7 height = 7.4, width = 10.5,
         units = "cm")
}

main <- function(args) {
  num_sims <- as.integer(args[1])
  ## num_sims <- 10
  log_files <- sprintf("out/tutorial-4-id-%d-mcmc.log", seq.int(num_sims))
  summary_jsons <-
    sprintf("out/tutorial-4-id-%d-summary.json", seq.int(num_sims))
  plot_df <- map2(log_files, summary_jsons, get_comparison_record) |>
    bind_rows()
  prevalence_png <- "out/tutorial-4-prevalence-estimate-summary.png"
  summary_csv <- "out/tutorial-4-estimate-summary.csv"
  required_ess <- 10
  write.table(x = plot_df,
              file = summary_csv,
              sep = ",",
              row.names = FALSE)

  print(plot_df)
  print("The number of times a successful run contained the prevalence...")
  with(
    data = filter(plot_df, min_ess > required_ess),
    ## data = plot_df,
    expr = {
      (prevalence_upper > prevalence) & (prevalence > prevalence_lower)
    }) |>
    table() |>
    print()

  make_prevalence_plot(filter(plot_df, min_ess > required_ess), prevalence_png)
}

if (!interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  main(args)
}
