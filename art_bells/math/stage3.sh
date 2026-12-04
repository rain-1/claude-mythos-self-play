#!/bin/bash
# after the 2^38 run: adopt its results and redraw the sheets that quote them
cd "$(dirname "$0")"
until [ -f data/stage2.done ]; do sleep 10; done
cp data/final.json data/final36.json
cp data/final38.json data/final.json
python3 stats.py data/first38.npy data/res38.json data/final.json > data/stats38.log 2>&1
cd ..
python3 town.py 4096 town_4096.png > /dev/null 2>&1
python3 river.py 2048 river_2048.png math/data/final.json > /dev/null 2>&1
python3 river.py 2048 towns_2048.png math/data/final.json bases > /dev/null 2>&1
python3 dovecote.py 2048 dovecote_2048.png math/data/final.json > /dev/null 2>&1
echo done > math/data/stage3.done
