suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(purrr))
library(reshape2)
library(ggplot2)
library(jsonlite)
library(magrittr)
library(coda)
library(stringr)
library(xml2)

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

ci_from_samples <- function(x) {
  as.numeric(quantile(x, probs=c(0.025, 0.500, 0.975)))
}

get_comparison_record <- function(log_fp, summary_fp, sim_fp, num_burn) {
  if (!file.exists(log_fp)) {
    return(data.frame(
      r0 = NA,
      r0_lower = NA,
      r0_point = NA,
      r0_upper = NA,
      prevalence = NA,
      prevalence_lower = NA,
      prevalence_point = NA,
      prevalence_upper = NA,
      min_ess = 0,
      log_size = 0,
      log_file = log_fp,
      total_sequences = NA,
      total_occurrences = NA
    ))
  }
  post_samples <- read_beast2_log(log_fp, burn = num_burn) |>
    select(-Sample, -clockRate)
  if (nrow(post_samples) < 100) {
    post_samples <- read_beast2_log(log_fp, burn = 0) |>
      select(-Sample, -clockRate)
  }
  post_mcmc <- as.mcmc(post_samples)

  final_prev_ci <- post_samples |>
    pluck("TTHistorySizes") |>
    ci_from_samples()
  sim_summary <- jsonlite::read_json(summary_fp)
  final_prev_true <- sim_summary |> pluck("final_prevalence") |> unlist()

  r0_ci <- post_samples |>
    pluck("TTR0") |>
    ci_from_samples()
  sim_params <- jsonlite::read_json(sim_fp)

  data.frame(
    r0 = sim_params$r0,
    r0_lower = r0_ci[1],
    r0_point = r0_ci[2],
    r0_upper = r0_ci[3],
    prevalence = final_prev_true,
    prevalence_lower = final_prev_ci[1],
    prevalence_point = final_prev_ci[2],
    prevalence_upper = final_prev_ci[3],
    min_ess = min(effectiveSize(post_mcmc)),
    log_size = nrow(post_samples),
    log_file = log_fp,
    total_sequences = sim_summary$total_sequences[[1]],
    total_occurrences = sim_summary$total_occurrences[[1]]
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
        ymax = prevalence_upper
      ),
      size = 2,
      alpha = 0.3
    ) +
    geom_point(
      data = plot_df,
      mapping = aes(
        x = prevalence,
        y = prevalence_point
      )
    ) +
    scale_y_log10() +
    scale_x_log10() +
    labs(x = "Prevalence", y = "Estimated prevalence") +
    theme_bw()
  ggsave(filename = prevalence_png,
         plot = prev_gg,
         height = 10.5, width = 14.8,
         ## A5 height = 14.8, width = 21.0,
         ## A6 height = 10.5, width = 14.8,
         ## A7 height = 7.4, width = 10.5,
         units = "cm")
}

make_r0_plot <- function(plot_df, r0_png) {
  r0_gg <- ggplot() +
    geom_abline(intercept = 0, slope = 1) +
    geom_linerange(
      data = plot_df,
      mapping = aes(
        x = r0,
        ymin = r0_lower,
        ymax = r0_upper
      ),
      size = 2,
      alpha = 0.3
    ) +
    geom_point(
      data = plot_df,
      mapping = aes(
        x = r0,
        y = r0_point
      )
    ) +
    labs(x = "R-naught", y = "Estimated R-naught") +
    theme_bw()
  ggsave(filename = r0_png,
         plot = r0_gg,
         height = 10.5, width = 14.8,
         ## A5 height = 14.8, width = 21.0,
         ## A6 height = 10.5, width = 14.8,
         ## A7 height = 7.4, width = 10.5,
         units = "cm")
}

#' Get the filepaths for the various results of other computations.
get_computation_filepaths <- function() {
  matching_files <- function(pattern) {
    list.files(path = "out",pattern = pattern,full.names = TRUE)
  }
  log_files <- matching_files("tutorial-4-id-[0-9]+-r0-mcmc.log")
  summary_jsons <- matching_files("tutorial-4-id-[0-9]+-summary.json")
  sim_param_jsons <- matching_files("tutorial-4-id-[0-9]+-simulation.json")

  ## Because we run all the simulations before carrying out the logging we only
  ## expect to have log files for a subset of the simulations.
  num_log_files <- length(log_files)
  if (num_log_files > length(summary_jsons) |
      length(summary_jsons) != length(sim_param_jsons)) {
    stop("Could not find correct files.")
  }

  ## We need to extract just the simulation files relevant to the log files we
  ## have.
  my_pattern <- log_files |>
    str_extract(pattern = "id-[0-9]+-") |>
    str_flatten(collapse="|")
  sj_mask <- summary_jsons |> str_detect(pattern = my_pattern)
  spj_mask <- sim_param_jsons |> str_detect(pattern = my_pattern)
  list(log_files,summary_jsons[sj_mask],sim_param_jsons[spj_mask])
}

read_mcmc_params <- function(config_xml) {
  config_xml <- "config.xml"
  config <- read_xml(config_xml)
  num_burn <- config |>
    xml_find_first("//mcmc/numBurn") |>
    xml_attr("value") |>
    as.integer()
  min_ess <- config |>
    xml_find_first("//mcmc/minESS") |>
    xml_attr("value") |>
    as.numeric()
  list(
    num_burn = num_burn,
    min_ess = min_ess
  )
}

main <- function(args) {
  mcmc_params <- read_mcmc_params()
  plot_df <-
    get_computation_filepaths() |>
    pmap(\(x,y,z) get_comparison_record(x, y, z, mcmc_params$num_burn)) |>
    bind_rows()
  prevalence_png <- "out/tutorial-4-prevalence-estimate-summary.png"
  r0_png <- "out/tutorial-4-r0-estimate-summary.png"
  summary_csv <- "out/tutorial-4-estimate-summary.csv"
  write.table(x = plot_df,
              file = summary_csv,
              sep = ",",
              row.names = FALSE)

  print(plot_df)
  print("The number of times a successful run contained the prevalence...")
  with(
    data = filter(plot_df, min_ess > mcmc_params$min_ess),
    expr = {
      ((prevalence_upper > prevalence) & (prevalence > prevalence_lower)) |>
        table() |>
        print()
    })
  print("The number of times a successful run contained the reproduction number...")
  with(
    data = filter(plot_df, min_ess > mcmc_params$min_ess),
    expr = {
      ((r0_upper > r0) & (r0 > r0_lower)) |>
        table() |>
        print()
    })

  make_prevalence_plot(
    filter(plot_df, min_ess > mcmc_params$min_ess),
    prevalence_png
  )
  make_r0_plot(filter(plot_df, min_ess > mcmc_params$min_ess), r0_png)
}

if (!interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  main(args)
}
