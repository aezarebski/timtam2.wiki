#!/usr/bin/env sh

NUM_SIMS=10

Rscript run-simulations.R $NUM_SIMS
sh run-simulations.sh
Rscript make-beast-xml.R $NUM_SIMS
bash run-mcmc.sh $NUM_SIMS
Rscript summarise-coverage.R $NUM_SIMS
