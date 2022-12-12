


#' A dataframe reporting the empirical coverage of the credible intervals based
#' on the posterior samples at a range of desired coverage levels.
#'
#' @param xss list of numeric vectors of posterior samples
#' @param x0s list of true values
#' @param bs list of desired coverage levels
#'
coverage_records <- function(xss, x0s, bs) {
  credible_interval <- function(xs, b) {
    as.numeric(quantile(x = xs, probs = c((1 - b) / 2, 1 - (1 - b) / 2)))
  }

  cov_prob_est <- function(crd_ints, x0s) {
    crd_contains_truth = \(crd_int, x0) crd_int[1] <= x0 & x0 <= crd_int[2]
    tmp <- as.list(
      table(as.logical(purrr::map2(crd_ints, x0s, crd_contains_truth)))
    )
    if (!is.element("TRUE", names(tmp))) {
      tmp$`TRUE` <- 0
    }
    if (!is.element("FALSE", names(tmp))) {
      tmp$`FALSE` <- 0
    }
    qbeta(p = c(0.025, 0.5,  0.975),
          shape1 = tmp$`TRUE` + 0.5, shape2 = tmp$`FALSE` + 0.5)
  }

  f <- function(b) {
    cris <- purrr::map(xss, \(xs) credible_interval(xs, b))
    cpe <- cov_prob_est(cris, x0s)
    data.frame(desired = b,
               empirical_lower = cpe[1],
               empirical_med = cpe[2],
               empirical_upper = cpe[3])
  }
  dplyr::bind_rows(purrr::map(bs, f))
}

#' The original dataframe of posterior samples if they meed a minimum effective
#' sample size otherwise it is empty.
#'
filtered_for_min_ess <- function(mcmc_samples, min_needed_ess) {
  coda_mcmc <- coda::as.mcmc(dplyr::select(mcmc_samples, -log_file))
  if (min_needed_ess <= min(coda::effectiveSize(coda_mcmc))) {
    mcmc_samples
  } else {
    data.frame()
  }
}

summarise_post_samples <- function(mcmc_samples, epi_summary, params, ci_prob,
                                   uid) {
  coda_mcmc <- coda::as.mcmc(dplyr::select(mcmc_samples, -log_file))
  r0_ci <- ci_from_samples(mcmc_samples$TTR0, ci_prob)
  final_prev <- epi_summary$final_prevalence
  prev_ci <- ci_from_samples(mcmc_samples$TTHistorySizes, ci_prob)

  summary_df <- data.frame(
    uid = uid,
    min_ess = min(coda::effectiveSize(coda_mcmc)),
    num_samples = nrow(mcmc_samples),
    ci_prob = ci_prob,
    r0_true = params$r0,
    r0_lower = r0_ci[1],
    r0_point = r0_ci[2],
    r0_upper = r0_ci[3],
    contains_r0 = r0_ci[1] < params$r0 & params$r0 < r0_ci[3],
    prevalence_true = final_prev,
    prevalence_lower = prev_ci[1],
    prevalence_point = prev_ci[2],
    prevalence_upper = prev_ci[3],
    contains_prevalence = (prev_ci[1] < final_prev & final_prev < prev_ci[3])
  ) |>
    dplyr::bind_cols(as.data.frame(epi_summary))
  return(summary_df)
}

summarise_epidemic <- function(uid, params, sim) {
  if (is.null(sim$left)) {
    sim_df <- sim$right$simulation
    result <- list(
      left = NULL,
      right =list(
        final_prevalence = tail(sim_df$x, 1),
        total_sequences = tail(sim_df$psi, 1),
        total_occurrences = tail(sim_df$omega, 1)
      )
    )
  } else {
    result <- sim
  }
  return(result)
}

plot_prevalence_estimates <- function(mcmc_summary) {
  ggplot() +
    geom_abline(intercept = 0, slope = 1) +
    geom_linerange(
      data = mcmc_summary,
      mapping = aes(
        x = prevalence_true,
        ymin = prevalence_lower,
        ymax = prevalence_upper
      ),
      size = 2,
      alpha = 0.3
    ) +
    geom_point(
      data = mcmc_summary,
      mapping = aes(
        x = prevalence_true,
        y = prevalence_point,
        colour = contains_prevalence
      )
    ) +
    scale_y_log10() +
    scale_x_log10() +
    labs(x = "Prevalence", y = "Estimated prevalence") +
    theme_bw()
}

plot_r0_estimates <- function(mcmc_summary) {
  ggplot() +
    geom_abline(intercept = 0, slope = 1) +
    geom_linerange(
      data = mcmc_summary,
      mapping = aes(
        x = r0_true,
        ymin = r0_lower,
        ymax = r0_upper
      ),
      size = 2,
      alpha = 0.3
    ) +
    geom_point(
      data = mcmc_summary,
      mapping = aes(
        x = r0_true,
        y = r0_point,
        colour = contains_r0
      )
    ) +
    labs(x = "R-naught", y = "Estimated R-naught") +
    theme_bw()
}

save_plot_a6 <- function(gg, fn) {
 ggsave(filename = fn,
        plot = gg,
        height = 10.5, width = 14.8,
        units = "cm")
 return(fn)
}

write_score_card <- function(mcmc_summary, ci_prob, output_file) {
  prev_table <- as.list(table(mcmc_summary$contains_prevalence))
  r0_table <- as.list(table(mcmc_summary$contains_r0))
  num_records <- nrow(mcmc_summary)
  result <- list(
    contains_prevalence = prev_table,
    prevalence_well_calibrated =
      calibration_test(prev_table$`TRUE`, num_records, prob = ci_prob),
    contains_r0 = r0_table,
    r0_well_calibrated = calibration_test(r0_table$`TRUE`, num_records,
                                          prob = ci_prob),
    ess_summary = as.list(summary(mcmc_summary$min_ess))
  )
  write_json(
    x = result,
    path = output_file,
    pretty = TRUE,
    auto_unbox = TRUE
  )
  return(output_file)
}
