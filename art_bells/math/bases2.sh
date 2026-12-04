#!/bin/bash
cd "$(dirname "$0")"
for a in 4 8 9; do
  ORD_BASE=$a python3 orders_base.py 32 data/base$a.npz > data/base$a.orders.log 2>&1
  python3 bases.py $a > data/base$a.log 2>&1
done
echo done > data/bases2.done
