#!/usr/bin/env bash
set -eo pipefail
source /usr/lib/openfoam/openfoam2606/etc/bashrc
cd /study/moving35
checkMesh -allGeometry -allTopology 2>&1 | tee log.mesh
grep -q 'Mesh OK\.' log.mesh
case "$MODE35" in
 sweep|map) solver=moveDynamicMesh ;;
 flow|probe) solver=overPimpleDyMFoam ;;
 *) exit 4 ;;
esac
"$solver" 2>&1 | tee log.solve
test -s live35.csv
test -s positions35.csv
