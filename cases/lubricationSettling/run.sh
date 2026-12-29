#!/bin/bash
# Verification of the lubrication force: a particle settling onto a wall.
# Usage: run.sh [0|1]   0 = no lubrication, 1 = with (default 1)
cd "${0%/*}" || exit
. ${WM_PROJECT_DIR:?}/bin/tools/RunFunctions

on=${1:-1}
runApplication blockMesh
./mkcloud.sh $on 10 200          # 10 um particle released 200 um above the wall
rm -rf 0 && cp -r 0.orig 0
runApplication $(getApplication)
python3 compare.py
