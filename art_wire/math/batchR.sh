#!/bin/bash
# symmetric tabu runs for 64 in [1,364]
for sd in $(seq $1 $2); do ./tabu2 364 64 R 0 $sd 4000000 >> batchR_$1.txt; grep -q FOUND batchR_$1.txt && break; done
