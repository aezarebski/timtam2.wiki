#!/usr/bin/env bash

echo "Starting"

pids=()

for i in $(seq $1 $2)
do
    echo $i
    ./lib/beast/bin/beast -seed 1 -overwrite out/tutorial-4-id-$i-r0.xml & pids+=($!)
done

wait "${pids[@]}"
echo "Finished :)"
