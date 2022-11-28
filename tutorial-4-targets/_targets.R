# Created by use_targets().
# Follow the comments below to fill in this target script.
# Then follow the manual to check and run the pipeline:
#   https://books.ropensci.org/targets/walkthrough.html#inspect-the-pipeline # nolint

# Load packages required to define the pipeline:
library(targets)
# library(tarchetypes) # Load other packages as needed. # nolint

# Set target options:
tar_option_set(
  packages = c("processx", "dplyr", "purrr", "stringr", "ape"),
  format = "rds" # default storage format
)

# tar_make_clustermq() configuration (okay to leave alone):
options(clustermq.scheduler = "multicore")

# tar_make_future() configuration (okay to leave alone):
# Install packages {{future}}, {{future.callr}}, and {{future.batchtools}} to allow use_targets() to configure tar_make_future() options.

# Run the R scripts in the R/ folder with your custom functions:
tar_source()
# source("other_functions.R") # Source other scripts as needed. # nolint



list(
  tar_target(num_sims, get_num_sims()),
  tar_target(uids, make_uids(num_sims)),
  tar_target(params, simulate_parameters(uids), pattern = map(uids)),
  tar_target(
    epidemic,
    simulate_epidemic(uids, params),
    pattern = map(uids, params)
  ),
  tar_target(
    msa,
    simulate_genomes(epidemic$recon_tree, params),
    map(epidemic, params)
  )
)
