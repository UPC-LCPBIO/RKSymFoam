#!/bin/bash
cd "${0%/*}" || exit                                # Run from this directory
. ${WM_PROJECT_DIR:?}/bin/tools/RunFunctions        # Tutorial run functions
#------------------------------------------------------------------------------

python3 setup.py "$@"                               # Mesh, inlet profile, particles

cp -r 0.orig 0

runApplication $(getApplication)

python3 compare.py

#------------------------------------------------------------------------------
