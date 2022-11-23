#!/usr/bin/env sh

for i in `seq 1 5`;
do
    FROM_SIM_NUM=$(((i-1) * 10 + 1))
    TO_SIM_NUM=$((i * 10))
    Rscript run-simulations.R $FROM_SIM_NUM $TO_SIM_NUM
    sh run-simulations.sh
    Rscript make-beast-xml.R $FROM_SIM_NUM $TO_SIM_NUM
    bash run-mcmc.sh $FROM_SIM_NUM $TO_SIM_NUM
done
