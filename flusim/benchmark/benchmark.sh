set -eo pipefail
for c in case[0-9]; do
  (cd "$c/$GRID/mesh"; surfaceCheck -checkSelfIntersection constant/triSurface/hull.stl > surface.log 2>&1;echo "$c"; grep -E 'Surface is |intersection|Writing' surface.log; if [ -e selfInterPoints.obj ];then head -n 4 selfInterPoints.obj;fi)
  if grep -q 'Surface is not self-intersecting' "$c/$GRID/mesh/surface.log" && [ ! -d "$GRID" ];then cp -R "$c/$GRID" .;echo "Selected $c"; fi
done
test -d "$GRID"
cd "$GRID"
(
 cd mesh
 cp surface.log log.surfaceCheck
 blockMesh > log.blockMesh 2>&1
 snappyHexMesh -overwrite > log.snappyHexMesh 2>&1
 checkMesh > log.checkMesh 2>&1
 grep -E 'cells:|regions:|Mesh OK|Failed' log.checkMesh
 grep -q 'Mesh OK' log.checkMesh
)
printf '%s\n' speed-* | xargs -P 5 -n1 bash -ec 'cp -r mesh/constant/polyMesh "$1/constant/";cd "$1";echo "Starting $1";simpleFoam > log.simpleFoam 2>&1;tail -4 log.simpleFoam' --
