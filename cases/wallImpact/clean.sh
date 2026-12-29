#!/bin/bash
cd "${0%/*}" || exit 1
rm -rf 0 4e-06 constant/polyMesh constant/particleTable \
    constant/kinematicCloudProperties case.json log.* results
