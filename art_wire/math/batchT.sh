#!/bin/bash
for sd in $(seq 1 40); do ./tabu 364 64 $sd 3000000 w64init.txt >> batchT.txt; grep -q FOUND batchT.txt && break; done
