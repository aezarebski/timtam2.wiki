#!/usr/bin/env Rscript

## targets::tar_make()
targets::tar_make_clustermq(workers = 15)

## if (FALSE) {
##   tar_make()
##   tar_load(mcmc_samples)
##   tar_load(mcmc_summary)
##   tar_load(epi_summary)
## }
