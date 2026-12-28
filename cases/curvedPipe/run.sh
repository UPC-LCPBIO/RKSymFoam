#!/bin/bash
# Usage: run.sh [Re] [level] [solver]
cd "${0%/*}" || exit
Re=${1:-1000}; level=${2:-0.7}; solver=${3:-RKSymProjFoam}
./clean.sh
python3 setup.py "$Re" "$level" || exit 1
sed -i "s/^application .*/application     $solver;/" system/controlDict
rm -rf 0 && cp -r 0.orig 0
$solver > log.$solver 2>&1
tail -3 log.$solver
