#!/bin/bash
# stage 1: finish 2^36;  stage 2: extend to 2^38
cd "$(dirname "$0")"
while pgrep -f "orders.py 36" > /dev/null; do sleep 5; done
python3 boundaries.py 36 data/first36.npy > data/bound36.log 2>&1
python3 merge.py data/all36.npz data/short32.npz data/wide_0*.npz > data/merge36.log 2>&1
python3 analysis.py data/all36.npz data/first36.npy data/res36.json > data/analysis36.log 2>&1
B=$(python3 -c "import json;print(json.load(open('data/res36.json'))['blocks'])")
python3 final.py data/final.json data/all36.npz --checked $B > data/final36.log 2>&1
echo STAGE1 DONE > data/stage1.done
BASE=$(tail -1 data/orders36.log | sed 's/.*primes so far \([0-9]*\).*/\1/')
python3 orders.py 38 data/wider 36 $BASE > data/orders38.log 2>&1
python3 boundaries.py 38 data/first38.npy > data/bound38.log 2>&1
python3 merge.py data/all38.npz data/all36.npz data/wider_*.npz > data/merge38.log 2>&1
python3 analysis.py data/all38.npz data/first38.npy data/res38.json > data/analysis38.log 2>&1
B=$(python3 -c "import json;print(json.load(open('data/res38.json'))['blocks'])")
python3 final.py data/final38.json data/all38.npz --checked $B > data/final38.log 2>&1
echo STAGE2 DONE > data/stage2.done
