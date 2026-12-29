#!/bin/bash
# one.sh <flow directory> <d_um> <U> <target> <results file>: particles in one flow
set -e
run=$1/d$2; rm -rf "$run"; mkdir -p "$run/0"
cp -r system 0.orig ./*.py "$run"; cp -r constant "$run"; cp -r "$1"/constant/polyMesh "$run/constant/"
cp "$1/flow.json" "$1/system/flowRate" "$run/" ; cp "$1/system/flowRate" "$run/system/"
last=$(cd "$1" && ls -d [0-9]* | sort -g | tail -1)
cp "$1/$last"/{U,p} "$run/0/"
cd "$run"
python3 particles.py "$2" "$4"
RKSymProjFoam > log 2>&1 || { tail -20 log; exit 1; }
python3 extract.py "$3" "$5"
