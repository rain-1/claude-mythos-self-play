#!/bin/sh
# batch: best of several seeds per n
for n in 9 10 11 12 13 14; do for s in 1 2 3; do ./sa $n 300000000 $s 6 0.8 0.15; done; done
