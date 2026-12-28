#!/bin/bash
cd "${0%/*}" || exit
rm -rf 0 constant/polyMesh log.* case.json system/blockMeshDict system/controlDict 0.orig/U
rm -rf $(ls -d [0-9]* 2>/dev/null | grep -v '^0\.orig$')
