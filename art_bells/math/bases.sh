#!/bin/bash
# the same question for other bases a:  m_ij = [ p_j | a^(p_i - 1) - 1 ],  all primes below 2^32
cd "$(dirname "$0")"
for a in 3 5 6 7 10 11 12 13; do
  ORD_BASE=$a python3 orders_base.py 32 data/base$a.npz > data/base$a.orders.log 2>&1
  python3 bases.py $a > data/base$a.log 2>&1
done
echo done > data/bases.done
