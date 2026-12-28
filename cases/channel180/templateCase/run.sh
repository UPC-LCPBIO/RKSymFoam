#!/bin/bash
cd "${0%/*}" || exit                                # Run from this directory
. ${WM_PROJECT_DIR:?}/bin/tools/RunFunctions        # Tutorial run functions
#------------------------------------------------------------------------------

SOLVER=$1
SIMTYPE=$2
RKSCHEME=$3

# Checking input arguments - solver
if [[ $SOLVER == "icoFoam" ]]; then
    echo "Running with icoFoam"
    SIMTYPEREQUIRED="false"
    RKSCHEMEREQUIRED="false"
elif [[ $SOLVER == "pimpleFoam" ]]; then
    echo "Running with pimpleFoam"
    SIMTYPEREQUIRED="true"
    RKSCHEMEREQUIRED="false"
elif [[ $SOLVER == "RKSymFoam" ]]; then
    echo "Running with RKSymFoam"
    SIMTYPEREQUIRED="true"
    RKSCHEMEREQUIRED="true"
elif [[ $SOLVER == "RKSymProjFoam" ]]; then
    echo "Running with RKSymProjFoam"
    SIMTYPEREQUIRED="true"
    RKSCHEMEREQUIRED="true"
else
    echo "Please enter solver <icoFoam>, <pimpleFoam>, <RKSymFoam> or <RKSymProjFoam> as first argument"
    exit
fi

# Checking input arguments - simulation type
if [[ $SIMTYPEREQUIRED == "true" ]]; then
    if [[ $SIMTYPE != "LES" ]] && [[ $SIMTYPE != "laminar" ]]; then
        echo "Please enter simulation type <LES> or <laminar> as second argument, use <laminar> for DNS"
        exit
    fi
else
    if [[ $SIMTYPE != "" ]]; then
        echo "Simulation type input not needed, set to <none>"
    fi
    SIMTYPE="none"
fi

# Checking input arguments - Runge-Kutta scheme
if [[ $RKSCHEMEREQUIRED == "true" ]]; then
    RKSCHEMES=(Alexander3 Ascher121 Ascher122 Ascher222 Ascher232 Ascher233 \
               BackwardEuler CrankNicolson DIRK2 DIRK3 DIRK4 ForwardEuler \
               Hairer5 ImplicitMidpoint Kutta PS3p5q PS4p7q Theta)
    if [[ ! " ${RKSCHEMES[*]} " =~ " ${RKSCHEME} " ]]; then
        echo "Please enter one of these Runge-Kutta schemes as third argument:"
        echo "    ${RKSCHEMES[*]}"
        exit
    fi
else
    if [[ $RKSCHEME != "" ]]; then
        echo "Runge-Kutta scheme input not needed, set to <none>"
    fi
    RKSCHEME="none"
fi

VARS="-DVARSOLVER=$SOLVER -DVARSIMTYPE=$SIMTYPE -DVARRKSCHEME=$RKSCHEME"

find $CASEPATH -name '*.m4' | while read IN; do
    OUT=$(echo $IN | rev | cut -c 4- | rev)

    m4 -P $VARS $IN > $OUT
done

cp -r 0.orig 0

runApplication blockMesh

#- Run serial
runApplication $(getApplication)

#- Run parallel 
#runApplication decomposePar
#runParallel $(getApplication)
#runApplication reconstructPar

runApplication postChannel

#------------------------------------------------------------------------------
