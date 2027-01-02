#!/usr/bin/env bash
source /usr/lib/openfoam/openfoam2606/etc/bashrc
set -eo pipefail
export PATH="/study:$PATH"
cd /study/moving35
checkMesh -allGeometry -allTopology 2>&1 | tee log.mesh
grep -q 'Mesh OK\.' log.mesh
flusimFoam36 2>&1 | tee log.solve
test -s live35.csv && test -s positions35.csv
