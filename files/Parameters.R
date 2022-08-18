suppressPackageStartupMessages(library(dplyr))
library(ggplot2)
library(magrittr)
suppressPackageStartupMessages(library(purrr))
set.seed(1)

simple_png <- "parameters-exp-geom-01.png"
multi_png <- "parameters-exp-geom-02.png"

if (basename(getwd()) != "timtam2.wiki") {
  warning("\nThis script assumes that it is being run from the root\ndirectory of the wiki. If this is not the case then the\nfiles generated may not be where you expect...\n")
}

comparison_plot_df <- function(exp_rate, time_delta) {
  scale_upper_lim <- qexp(p = 0.99, rate = exp_rate)

  x_domain <- seq(
    from = 0,
    to = scale_upper_lim,
    length.out = 500
  )
  x_pdf <- dexp(x = x_domain, rate = exp_rate)

  n_domain <- seq(
    from = 0,
    to = floor(scale_upper_lim / time_delta) - 1,
    by = 1)
  y_domain <- time_delta * (n_domain + 0.5)
  ## This expression comes from matching the means
  n_prob <- 2 * time_delta * exp_rate / (time_delta * exp_rate + 2)
  y_pmf <- (1 / time_delta) * dgeom(x = n_domain, prob = n_prob)

  data.frame(
    time = c(x_domain, y_domain),
    likelihood = c(x_pdf, y_pmf),
    model = rep(c("exp", "geom"), times = c(length(x_pdf), length(y_pmf))),
    resolution = as.character(round(time_delta * 365))
  )
}

rate_week_in_years <- 365 / 7
delta_days <- c(1, 2, 3, 4, 5, 6, 7) / 365

simple_plot_df <- comparison_plot_df(rate_week_in_years, delta_days[1])

fig_simple <- ggplot() +
  geom_line(
    data = filter(simple_plot_df, model == "exp"),
    mapping = aes(x = time, y = likelihood)
  ) +
  geom_point(
    data = filter(simple_plot_df, model == "geom"),
    mapping = aes(x = time, y = likelihood),
    shape = 1,
    size = 2
  ) +
  scale_y_log10() +
  labs(
    x = "Time (Years)",
    y = "Density",
    title = "Comparison of exponential and geometric distributions",
    subtitle =
      "Approximating the exponential with a geometric at a daily resolution"
  ) +
  theme_classic()

ggsave(
  filename = simple_png,
  plot = fig_simple,
  height = 10.5, width = 14.8,
  ## A5 height = 14.8, width = 21.0,
  ## A6 height = 10.5, width = 14.8,
  ## A7 height = 7.4, width = 10.5,
  units = "cm"
)

multi_plot_df <- delta_days |>
  map(\(dd) comparison_plot_df(rate_week_in_years, dd)) |>
  bind_rows()

fig_multi <- ggplot() +
  geom_point(
    data = filter(multi_plot_df, model == "geom"),
    mapping = aes(x = time,
                  y = likelihood,
                  colour = resolution),
    shape = 1,
    size = 3
  ) +
  geom_line(
    data = filter(multi_plot_df, model == "geom"),
    mapping = aes(x = time,
                  y = likelihood,
                  colour = resolution),
    size = 0.5
  ) +
  geom_line(
    data = filter(multi_plot_df, model == "exp"),
    mapping = aes(x = time,
                  y = likelihood),
    size = 1
  ) +
  scale_y_log10() +
  labs(
    x = "Time (Years)",
    y = "Density",
    colour = "Number of days",
    title = "Different resolutions of approximation"
  ) +
  theme_classic() +
  theme(legend.position = c(0.85, 0.75))

ggsave(filename = multi_png,
       plot = fig_multi,
       height = 10.5, width = 14.8,
       ## A5 height = 14.8, width = 21.0,
       ## A6 height = 10.5, width = 14.8,
       ## A7 height = 7.4, width = 10.5,
       units = "cm")
