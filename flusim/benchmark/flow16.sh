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
  deadline=$((SECONDS+budget))
  while (( SECONDS < deadline )); do
    sleep 30
    test -f log.simpleFoam || continue
    if tail -n 600 log.simpleFoam | awk '/time step continuity errors : sum local = / {for(i=1;i<=NF;i++) if($i=="local" && $(i+1)=="="){v=$(i+2); bad=(v+0>1 ? bad+1 : 0)}} END{exit !(bad>=5)}'; then
      echo "Persistent severe continuity error" > diverged16.txt
      break
    fi
  done
  echo action=writeNow > STOP16
) &
timer=$!
trap 'kill "$timer" 2>/dev/null || true' EXIT
timeout "$((budget+900))" mpirun --oversubscribe -np 4 simpleFoam -parallel > log.simpleFoam 2>&1

test ! -f diverged16.txt
