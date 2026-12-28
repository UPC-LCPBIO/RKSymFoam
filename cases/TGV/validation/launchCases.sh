#!/bin/bash

launchDir=$(pwd)
templateDir="$launchDir"/../templateCase

caseNames=(icoFoam RKSymFoam_BackwardEuler RKSymFoam_Kutta RKSymProjFoam_BackwardEuler RKSymProjFoam_Kutta)
solvers=(icoFoam RKSymFoam RKSymFoam RKSymProjFoam RKSymProjFoam)
simulationTypes=(none laminar laminar laminar laminar)
RKSchemes=(none BackwardEuler Kutta BackwardEuler Kutta)

for iRun in "${!caseNames[@]}"; do
    caseName="${caseNames[$iRun]}"
    solver="${solvers[$iRun]}"
    simulationType="${simulationTypes[$iRun]}"
    RKScheme="${RKSchemes[$iRun]}"

    if [[ -d $caseName ]]; then
        echo "$caseName" already exists, not overwriting
    else
        echo creating "$caseName"
        cp -r "$templateDir" "$caseName"

        cd "$caseName"

        source run.sh $solver $simulationType $RKScheme &

        cd "$launchDir"
    fi
done
    
