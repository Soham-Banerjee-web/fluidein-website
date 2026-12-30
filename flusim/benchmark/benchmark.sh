set -eo pipefail
cd standard
(
 cd mesh
 surfaceCheck -checkSelfIntersection constant/triSurface/hull.stl > log.surfaceCheck 2>&1
 blockMesh > log.blockMesh 2>&1
 snappyHexMesh -overwrite > log.snappyHexMesh 2>&1
 checkMesh > log.checkMesh 2>&1
 tail -30 log.checkMesh
)
printf '%s\n' speed-* | xargs -P 5 -n1 bash -ec 'cp -r mesh/constant/polyMesh "$1/constant/";cd "$1";echo "Starting $1";simpleFoam > log.simpleFoam 2>&1;tail -4 log.simpleFoam' --
