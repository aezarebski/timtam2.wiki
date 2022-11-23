#!/usr/bin/env sh

# FROM_SIM_NUM=1
# TO_SIM_NUM=10

# FROM_SIM_NUM=11
# TO_SIM_NUM=20

FROM_SIM_NUM=21
TO_SIM_NUM=30

Rscript run-simulations.R $FROM_SIM_NUM $TO_SIM_NUM
sh run-simulations.sh
Rscript make-beast-xml.R $FROM_SIM_NUM $TO_SIM_NUM
bash run-mcmc.sh $FROM_SIM_NUM $TO_SIM_NUM

# Rscript summarise-coverage.R
