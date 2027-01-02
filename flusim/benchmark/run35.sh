#!/usr/bin/env bash
source /usr/lib/openfoam/openfoam2606/etc/bashrc
set -eo pipefail
echo "ENV35 $(command -v checkMesh) $MODE35"
ldd /study/libFlusim35.so | grep 'not found' && exit 1 || true
cd /study/moving35
checkMesh -allGeometry -allTopology 2>&1 | tee log.mesh
grep -q 'Mesh OK\.' log.mesh
case "$MODE35" in
 sweep|map|crossing) solver=moveDynamicMesh ;;
 flow|probe|fixed|deflected|stroke|repeat|quarter|corrected|extra) solver=overPimpleDyMFoam ;;
 *) exit 4 ;;
esac
"$solver" 2>&1 | tee log.solve
test -s live35.csv
test -s positions35.csv
