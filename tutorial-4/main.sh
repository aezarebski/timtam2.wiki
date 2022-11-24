#!/usr/bin/env bash

NUM_BATCHES=5
BATCH_SIZE=10
echo "$(date) - starting the simulations..." >> main.log

for i in `seq 1 $NUM_BATCHES`;
do
    FROM_SIM_NUM=$(((i-1) * $BATCH_SIZE + 1))
    TO_SIM_NUM=$((i * $BATCH_SIZE))
    Rscript run-simulations.R $FROM_SIM_NUM $TO_SIM_NUM
    sh run-simulations-$FROM_SIM_NUM.sh
done

echo "$(date) - starting making the xml files..." >> main.log

for i in `seq 1 $NUM_BATCHES`;
do
    FROM_SIM_NUM=$(((i-1) * $BATCH_SIZE + 1))
    TO_SIM_NUM=$((i * $BATCH_SIZE))
    Rscript make-beast-xml.R $FROM_SIM_NUM $TO_SIM_NUM
done

echo "$(date) - starting making the mcmc..." >> main.log

for i in `seq 1 $NUM_BATCHES`;
do
    FROM_SIM_NUM=$(((i-1) * $BATCH_SIZE + 1))
    TO_SIM_NUM=$((i * $BATCH_SIZE))
    bash run-mcmc.sh $FROM_SIM_NUM $TO_SIM_NUM
done

echo "$(date) - reached end of main.sh" >> main.log
