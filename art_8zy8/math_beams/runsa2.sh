#!/bin/sh
for n in 16 14 20 18 24; do for s in 21 22; do ./sa2 $n 500000000 $s 6 0.8 0.15 - 10; done; done
