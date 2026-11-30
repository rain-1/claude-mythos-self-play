#!/bin/sh
for n in 12 14 11 13 10; do for s in 11 12; do ./sa $n 300000000 $s 6 0.8 0.15; done; done
