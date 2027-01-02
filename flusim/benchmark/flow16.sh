set -eo pipefail
cd sweepCase
if [[ "$RUN" == steady16-mesh-* ]]; then
  surfaceCheck -checkSelfIntersection constant/triSurface/assembly.stl > log.surfaceCheck 2>&1
  grep -q "Surface is closed" log.surfaceCheck
  grep -q "Surface is not self-intersecting" log.surfaceCheck
  blockMesh > log.blockMesh 2>&1
  snappyHexMesh -overwrite > log.snappyHexMesh 2>&1
  checkMesh > log.checkMesh 2>&1
  grep -q "Mesh OK." log.checkMesh
  exit
fi
budget=14400
if [ ! -f steady16.json ]; then
  budget=10800
  if [[ "$FLOW" == oblique-* ]]; then topoSet > log.topoSet 2>&1; fi
  decomposePar > log.decomposePar 2>&1
  # Project the initial target-flow velocity onto a solenoidal flux field.
  timeout 1200 mpirun --oversubscribe -np 4 potentialFoam -parallel -initialiseUBCs -noFunctionObjects > log.potentialFoam 2>&1
fi
# Allow artifact export before GitHub's six-hour limit. STOP16 is an abort
# function object, requesting a clean write rather than killing the solver.
(
  sleep "$budget"
  echo action=writeNow > STOP16
) &
timer=$!
trap 'kill "$timer" 2>/dev/null || true' EXIT
timeout "$((budget+900))" mpirun --oversubscribe -np 4 simpleFoam -parallel > log.simpleFoam 2>&1
