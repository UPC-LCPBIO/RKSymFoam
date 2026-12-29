#!/bin/bash
# Impinging jet of Johnson & Tong (2006), without an energy barrier.
# Usage: run.sh [level] [depositions per case]   default 1 10000
# About 20 minutes on two cores; run.sh 0.7 500 takes two minutes
cd "${0%/*}" || exit 1
level=${1:-1}; target=${2:-10000}
./clean.sh; mkdir -p runs results

flow()      # flow <U> <mL/min>
{(
    d=runs/U$1; mkdir -p $d; cp -r 0.orig constant system ./*.py $d; cd $d || exit 1
    echo "flowRate $(python3 -c "print($2*1e-6/60)");" > system/flowRate
    sed 's/ENDTIME/5/; s/DELTAT/0.1/' system/controlDict.template > system/controlDict
    python3 setup.py "$level" && blockMesh > log.blockMesh && topoSet > log.topoSet
    cp -r 0.orig 0
    # The slip velocity of the projection fades slowly at a large time step in
    # the thin cells on the wall, hence a second stage at a small one
    RKSymProjFoam > log.flow1 2>&1
    sed 's/ENDTIME/5.75/; s/DELTAT/0.005/; s/startFrom .*/startFrom latestTime;/;
         s/writeInterval .*/writeInterval 0.75;/' system/controlDict.template > system/controlDict
    RKSymProjFoam > log.flow2 2>&1
    postProcess -func writeCellCentres -latestTime > log.C 2>&1
    python3 flow.py 5.75
)}
export -f flow; export level
printf '%s\n' "2.12e-4 0.01" "6.37e-4 0.03" "1.06e-3 0.05" \
    | xargs -P 2 -L 1 bash -c 'flow $0 $1'
for U in 2.12e-4 6.37e-4 1.06e-3; do for d in 0.2 0.5 1.0 2.0; do echo "$U $d"; done; done \
    | xargs -P 2 -L 1 bash -c './one.sh runs/U$0 $1 $0 '"$target"' $PWD/results/flux.csv'
python3 compare.py
