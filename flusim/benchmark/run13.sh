source /usr/lib/openfoam/openfoam2606/etc/bashrc
set -e
if [[ "$RUN" == steady17-* ]]; then exec bash adaptive17.sh; fi
if [[ "$RUN" == steady16-* ]]; then exec bash flow16.sh; fi
if [[ "$RUN" == startup16-* ]]; then exec bash startup16.sh; fi
if [[ "$RUN" == steady-* ]]; then exec bash flow15.sh; fi
if [[ "$RUN" == startup-* ]]; then exec bash startup15.sh; fi
if [[ "$RUN" != mesh-* && "$RUN" != vp-*-disk-* ]]; then command -v wmake; fi
command -v pimpleFoam
cd sweepCase
if [ ! -f checkpoint13.json ]; then
if [ -f condition.json ]; then
surfaceCheck -checkSelfIntersection constant/triSurface/assembly.stl > log.surfaceCheck 2>&1
grep -q "Surface is not self-intersecting" log.surfaceCheck
blockMesh > log.blockMesh 2>&1
snappyHexMesh -overwrite > log.snappyHexMesh 2>&1
else
blockMesh > log.blockMesh 2>&1
fi
checkMesh > log.checkMesh 2>&1
tail -36 log.checkMesh
grep -q "Mesh OK" log.checkMesh
if [[ "$RUN" == mesh-* ]]; then exit 0; fi
topoSet > log.topoSet 2>&1
echo "FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; } numberOfSubdomains 4; method scotch;" > system/decomposeParDict
decomposePar > log.decomposePar 2>&1
fi
if [[ "$RUN" == full-* ]]; then
   if [[ -f checkpoint13.json ]]; then budget=18300; else budget=16200; fi
   (
     deadline=$((SECONDS+budget))
     while (( SECONDS < deadline )); do
       sleep 30
       test -f log.pimpleFoam || continue
       if tail -n 1000 log.pimpleFoam | awk '/^deltaT = / {dt=$3; found=1} END {exit !(found && dt+0<1.e-8)}'; then
         echo "Collapsed step, no usable checkpoint" | tee collapse.txt
         break
       fi
     done
     echo action=writeNow > STOP13
   ) &
   timer=$!
   trap 'kill "$timer" 2>/dev/null || true' EXIT
fi
timeout 18700 mpirun --oversubscribe -np 4 pimpleFoam -parallel > log.pimpleFoam 2>&1


test ! -f collapse.txt

