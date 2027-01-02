set -Eeo pipefail
trap 'rc=$?; echo "ADAPT17 command failed at line $LINENO (exit $rc): $BASH_COMMAND" >&2' ERR
if [[ "$RUN" == steady17-solve-* ]]; then exec bash flow16.sh; fi
# Verify the exact flags in the pinned runtime, before creating expensive meshes.
require_options() {
  local tool="$1"; shift
  command -v "$tool" || return 2
  local help
  help="$("$tool" -help-full 2>&1)"
  printf '%s\n' "$help"
  local opt
  for opt in "$@"; do
    if ! grep -Eq -- "(^|[[:space:]])${opt}([[:space:]]|$)" <<< "$help"; then
      echo "ADAPT17 unsupported option: $tool $opt" >&2
      return 2
    fi
  done
}
compatibility() {
  echo "OpenFOAM runtime: ${WM_PROJECT_VERSION:-unknown}"
  version="${WM_PROJECT_VERSION:-unknown}"
  test "${version#v}" = 2606
  require_options decomposePar -force -no-fields
  require_options snappyHexMesh -parallel -overwrite -dict
  require_options reconstructParMesh -constant
  require_options checkMesh -allTopology -allGeometry
  command -v surfaceFeatureExtract
  command -v surfaceCheck
  command -v mpirun
}
if [[ "$RUN" == steady17-compatibility ]]; then
  compatibility > log.compatibility17 2>&1
  cat log.compatibility17
  exit 0
fi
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
  compatibility > log.compatibility 2>&1
  surfaceCheck -checkSelfIntersection constant/triSurface/assembly.stl > log.surfaceCheck 2>&1
  grep -q "Surface is closed" log.surfaceCheck
  grep -q "Surface is not self-intersecting" log.surfaceCheck
  blockMesh > log.blockMesh 2>&1
  surfaceFeatureExtract > log.featureExtract 2>&1
  decomposePar -force -no-fields > log.coreDecompose 2>&1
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
