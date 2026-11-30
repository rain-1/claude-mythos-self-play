#!/bin/sh
# re-anneal from the best arrangement found, lower starting temperature
for n in 16 24 20; do ./sa2 $n 600000000 61 6 0.45 0.12 best_$n.txt 10; done
