set -eo pipefail
cd sweepCase
if [[ "$RUN" != steady-solve-* ]]; then
  surfaceCheck -checkSelfIntersection constant/triSurface/assembly.stl > log.surfaceCheck 2>&1
  grep -q "Surface is closed" log.surfaceCheck
  grep -q "Surface is not self-intersecting" log.surfaceCheck
  blockMesh > log.blockMesh 2>&1
  snappyHexMesh -overwrite > log.snappyHexMesh 2>&1
  checkMesh > log.checkMesh 2>&1
  tail -30 log.checkMesh
  grep -q "Mesh OK." log.checkMesh
  if [[ "$RUN" == steady-mesh-* ]]; then exit 0; fi
fi
if [[ "$FLOW" == oblique-* ]]; then topoSet > log.topoSet 2>&1; fi
decomposePar > log.decomposePar 2>&1
timeout 18000 mpirun --oversubscribe -np 4 simpleFoam -parallel > log.simpleFoam 2>&1
