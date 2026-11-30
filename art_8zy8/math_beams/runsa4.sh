#!/bin/sh
for n in 13 12 11 10 9 15 17; do for s in 31 32; do ./sa2 $n 400000000 $s 6 0.8 0.15 - 10; done; done
