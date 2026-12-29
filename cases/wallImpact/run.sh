#!/bin/bash
# Normal impact of single particles on a wall, against Wall et al. (1990).
# Usage: run.sh [application]   default RKSymProjFoam
cd "${0%/*}" || exit 1
app=${1:-RKSymProjFoam}
./clean.sh
blockMesh > log.blockMesh 2>&1 || { tail log.blockMesh; exit 1; }
for set in shipped physical calibrated; do
    for target in molybdenum silicon mica tedlar; do
        rm -rf 0 4e-06 && cp -r 0.orig 0
        python3 setup.py $target $set || exit 1
        $app > log.${target}_$set 2>&1 || { tail -20 log.${target}_$set; exit 1; }
        python3 extract.py || exit 1
    done
done
python3 compare.py
