#!/usr/bin/env sh

Rscript run-simulations.R 5
sh foo.txt
Rscript make-beast-xml.R
# Rscript run-mcmcs.R 5
bash bar.txt
Rscript summarise-coverage.R 5
