#!/usr/bin/env sh

NUM_SIMS=20

Rscript run-simulations.R $NUM_SIMS
sh foo.txt
Rscript make-beast-xml.R $NUM_SIMS
bash bar.txt $NUM_SIMS
Rscript summarise-coverage.R $NUM_SIMS
