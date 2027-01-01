set -e
cd sweepCase
topoSet > log.topoSet 2>&1
echo "FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; } numberOfSubdomains 4; method scotch;" > system/decomposeParDict
decomposePar > log.decomposePar 2>&1
timeout 14400 mpirun --oversubscribe -np 4 pimpleFoam -parallel > log.pimpleFoam 2>&1 &
solver=$!
trap 'kill "$solver" 2>/dev/null || true' EXIT
while kill -0 "$solver" 2>/dev/null; do
  sleep 30
  if tail -n 3000 log.pimpleFoam | awk '/^deltaT = / {a=($3+0 < 1e-8 ? a+1 : 0)} END {exit !(a>=6)}'; then
     echo "Adaptive time step collapsed; stopping the diagnostic"
     kill "$solver" 2>/dev/null || true
     wait "$solver" || true
     exit 2
  fi
done
wait "$solver"
