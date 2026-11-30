#!/bin/sh
# rounds of re-annealing from the current best (best_n.txt is refreshed by mktable.py)
for r in 1 2 3; do for n in $*; do python3 mktable.py > /dev/null 2>&1; [ -f best_$n.txt ] && ./sa2 $n 500000000 $((70+r)) 6 0.45 0.12 best_$n.txt 10; done; done
