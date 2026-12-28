#!/bin/bash
cd "${0%/*}" || exit

rm -rf 0 [1-9]* 0.[0-9]* constant/polyMesh constant/particlePositions constant/kinematicCloudProperties system/blockMeshDict 0.orig/U log.*
