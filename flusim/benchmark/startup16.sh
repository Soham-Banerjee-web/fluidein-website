set -eo pipefail
cd sweepCase
if [ ! -f checkpoint13.json ]; then
  topoSet > log.topoSet 2>&1
  echo "FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; } numberOfSubdomains 4; method scotch;" > system/decomposeParDict
  decomposePar > log.decomposePar 2>&1
  timeout 1200 mpirun --oversubscribe -np 4 potentialFoam -parallel -initialiseUBCs -noFunctionObjects > log.potentialFoam 2>&1
fi
(
  deadline=$((SECONDS+14400))
  while (( SECONDS < deadline )); do
     sleep 30
     test -f log.pimpleFoam || continue
     if tail -n 2000 log.pimpleFoam | awk '/^deltaT = / {a=($3+0 < 1e-8 ? a+1 : 0)} END {exit !(a>=6)}'; then
       echo "Adaptive step collapsed" | tee collapse.txt
       break
     fi
  done
  echo action=writeNow > STOP13
) &
timer=$!
trap 'kill "$timer" 2>/dev/null || true' EXIT
timeout 15300 mpirun --oversubscribe -np 4 pimpleFoam -parallel > log.pimpleFoam 2>&1
test ! -f collapse.txt
