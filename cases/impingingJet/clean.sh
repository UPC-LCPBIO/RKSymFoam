#!/bin/bash
cd "${0%/*}" || exit 1
rm -rf runs results __pycache__ system/{blockMeshDict,controlDict,flowRate} flow.json particles.json
