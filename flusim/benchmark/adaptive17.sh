set -eo pipefail
if [[ "$RUN" == steady17-solve-* ]]; then exec bash flow16.sh; fi
cd sweepCase
timed() {
  if test -x /usr/bin/time; then /usr/bin/time -v "$@"; else "$@"; fi
}
{
  echo "Host memory and disk before $RUN"
  grep -E 'MemTotal|MemAvailable' /proc/meminfo
  for f in /sys/fs/cgroup/memory.max /sys/fs/cgroup/memory.events; do if test -f "$f"; then cat "$f"; fi; done
  df -h .
} > "log.resources-$RUN"
if [[ "$RUN" == steady17-core-* ]]; then
  surfaceCheck -checkSelfIntersection constant/triSurface/assembly.stl > log.surfaceCheck 2>&1
  grep -q "Surface is closed" log.surfaceCheck
  grep -q "Surface is not self-intersecting" log.surfaceCheck
  blockMesh > log.blockMesh 2>&1
  surfaceFeatureExtract > log.featureExtract 2>&1
  decomposePar -force -noFields > log.coreDecompose 2>&1
  cp system/snappyHexMeshDict system/snappyCoreDict
  timed mpirun --oversubscribe -np 4 snappyHexMesh -parallel -overwrite -dict system/snappyCoreDict > log.core 2>&1
  rm -rf constant/polyMesh
  timed reconstructParMesh -constant > log.coreReconstruct 2>&1
  checkMesh -allTopology -allGeometry > log.coreCheck 2>&1
  grep -q "Mesh OK." log.coreCheck
  cp constant/polyMesh/boundary coreBoundary
  # Keep the complete decomposed snapped mesh, including cell/point levels.
  tar -cf core-ranks.tar processor[0-9]*
elif [[ "$RUN" == steady17-layers-* ]]; then
  test -f core-ranks.tar
  rm -rf processor[0-9]*
  tar -xf core-ranks.tar
  timed mpirun --oversubscribe -np 4 snappyHexMesh -parallel -overwrite > log.snappyHexMesh 2>&1
  rm -rf constant/polyMesh
  timed reconstructParMesh -constant > log.layerReconstruct 2>&1
  checkMesh -allTopology -allGeometry > log.checkMesh 2>&1
  grep -q "Mesh OK." log.checkMesh
else
  echo "Unknown adaptive stage $RUN" >&2
  exit 2
fi
