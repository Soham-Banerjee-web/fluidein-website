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
  require_options checkMesh -allTopology -allGeometry -writeSets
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
# checkMesh writes the exact failing sets for visualization. Stages are kept
# separately so a snap failure cannot overwrite the castellation evidence.
reconstruct_check() {
  local stage="$1"
  rm -rf constant/polyMesh
  timed reconstructParMesh -constant > "log.${stage}Reconstruct" 2>&1 || return
  checkMesh -allTopology -allGeometry -writeSets vtk > "log.${stage}Check" 2>&1 || return
  mkdir -p "meshDiagnostics/$stage"
  if test -d constant/polyMesh/sets; then
    cp -r constant/polyMesh/sets "meshDiagnostics/$stage/sets"
  fi
  if command -v python3 >/dev/null; then python3 ../topology19.py . "$stage" || echo "Topology diagnostic unavailable"; else echo "python3 unavailable for topology diagnostic"; fi
  # Preserve compact native connectivity if runtime parsing cannot complete.
  if ! grep -q '"available": true' "meshDiagnostics/$stage/topology.json" 2>/dev/null; then
    mkdir -p "meshDiagnostics/$stage/native"
    for f in constant/polyMesh/owner constant/polyMesh/neighbour constant/polyMesh/sets/concaveCells processor[0-9]*/constant/polyMesh/cellLevel processor[0-9]*/constant/polyMesh/cellProcAddressing; do
      if test -f "$f"; then cp --parents "$f" "meshDiagnostics/$stage/native/"; fi
    done
  fi
  if test -d postProcessing; then
    # checkMesh writes VTK sets beneath postProcessing. Separate from solver
    # monitors and preserve the exact locations for offline examination.
    mv postProcessing "meshDiagnostics/$stage/postProcessing"
  fi
}
if [[ "$RUN" == steady17-core-* ]]; then
  compatibility > log.compatibility 2>&1
  surfaceCheck -checkSelfIntersection constant/triSurface/assembly.stl > log.surfaceCheck 2>&1
  grep -q "Surface is closed" log.surfaceCheck
  grep -q "Surface is not self-intersecting" log.surfaceCheck
  blockMesh > log.blockMesh 2>&1
  if grep -q "explicitFeatureSnap true;" system/snappyHexMeshDict; then
    surfaceFeatureExtract > log.featureExtract 2>&1
  fi
  decomposePar -force -no-fields > log.coreDecompose 2>&1
  cp system/snappyHexMeshDict system/snappyCoreDict
  sed 's/^snap true;/snap false;/' system/snappyCoreDict > system/snappyCastDict
  timed mpirun --oversubscribe -np 4 snappyHexMesh -parallel -overwrite -dict system/snappyCastDict > log.cast 2>&1
  reconstruct_check cast
  # A defective intermediate is not eligible for qualification. Permit
  # snapping only if the ordinary core check passes (no invalid topology,
  # volumes, pyramids, etc.) and retain the strict pre-snap evidence.
  checkMesh > log.castBasic 2>&1
  grep -q "Mesh OK." log.castBasic
  if ! grep -q "Mesh OK." log.castCheck; then
    grep -q "Failed 1 mesh checks." log.castCheck
    grep -q "Concave cells (using face planes)" log.castCheck
    echo "ADAPT18 castellation concavity only; testing whether snapping corrects intermediate defects"
  fi
  sed 's/^castellatedMesh true;/castellatedMesh false;/' system/snappyCoreDict > system/snappySnapDict
  timed mpirun --oversubscribe -np 4 snappyHexMesh -parallel -overwrite -dict system/snappySnapDict > log.core 2>&1
  reconstruct_check core
  grep -q "Mesh OK." log.coreCheck
  ! grep -Eq "Failed [1-9][0-9]* mesh checks?" log.coreCheck
  cp constant/polyMesh/boundary coreBoundary
  # Keep the complete decomposed snapped mesh, including cell/point levels.
  tar -cf core-ranks.tar processor[0-9]*
elif [[ "$RUN" == steady17-poly20-* ]]; then
  require_options polyDualMesh -overwrite
  checkMesh -allTopology -allGeometry -writeSets vtk > log.polyInputCheck 2>&1
  grep -q "Mesh OK." log.polyInputCheck
  ! grep -Eq "Failed [1-9][0-9]* mesh checks?" log.polyInputCheck
  polyDualMesh 60 -overwrite > log.polyDualMesh 2>&1
  checkMesh -allTopology -allGeometry -writeSets vtk > log.polyCheck 2>&1
  grep -q "Mesh OK." log.polyCheck
  ! grep -Eq "Failed [1-9][0-9]* mesh checks?" log.polyCheck
elif [[ "$RUN" == steady17-time20-* ]]; then
  decomposePar > log.timeDecompose 2>&1
  timeout 14400 mpirun --oversubscribe -np 4 pimpleFoam -parallel > log.pimple20 2>&1
elif [[ "$RUN" == steady17-import20-* ]]; then
  command -v gmshToFoam
  if [[ "$RUN" == *24* ]]; then
    foamDictionary system/controlDict -entry writeFormat -set ascii
    foamDictionary system/controlDict -entry writePrecision -set 17
    foamDictionary system/controlDict -entry writeCompression -set off
  fi
  if [[ "$RUN" != *structured* ]]; then
    surfaceCheck -checkSelfIntersection constant/triSurface/assembly.stl > log.surfaceCheck 2>&1
    grep -q "Surface is closed" log.surfaceCheck
    grep -q "Surface is not self-intersecting" log.surfaceCheck
  fi
  if [[ "$RUN" == steady17-import20-structured24-verified29 ]]; then
    require_options gmshToFoam -keepOrientation
    gmshToFoam -keepOrientation alternative.msh > log.gmshToFoam 2>&1
  else
    gmshToFoam alternative.msh > log.gmshToFoam 2>&1
  fi
elif [[ "$RUN" == steady17-external26-import ]]; then
  gmshToFoam alternative.msh > log.gmshToFoam 2>&1
elif [[ "$RUN" == steady17-external26-solve ]]; then
  checkMesh -allTopology -allGeometry -writeSets vtk -writeAllFields > log.checkMesh 2>&1
  grep -q "Mesh OK." log.checkMesh
  ! grep -Eq "Failed [1-9][0-9]* mesh checks?" log.checkMesh
  simpleFoam > log.simpleFoam 2>&1
elif [[ "$RUN" == steady17-channel25 ]]; then
  blockMesh > log.blockMesh 2>&1
  checkMesh -allTopology -allGeometry > log.checkMesh 2>&1
  grep -q "Mesh OK." log.checkMesh
  ! grep -Eq "Failed [1-9][0-9]* mesh checks?" log.checkMesh
  simpleFoam > log.simpleFoam 2>&1
  postProcess -func writeCellCentres -latestTime > log.cellCentres 2>&1
elif [[ "$RUN" == steady17-periodic24-* ]]; then
  createPatch -overwrite > log.createPatch 2>&1
elif [[ "$RUN" == steady17-check24-* ]]; then
  checkMesh -allTopology -allGeometry -writeSets vtk -writeAllFields > log.checkMesh 2>&1
  if test -d postProcessing; then mv postProcessing meshCheckSets; fi
  grep -q "Mesh OK." log.checkMesh
  ! grep -Eq "Failed [1-9][0-9]* mesh checks?" log.checkMesh
elif [[ "$RUN" == steady17-check20-* ]]; then
  checkMesh -allTopology -allGeometry -writeSets vtk > log.checkMesh 2>&1
  grep -q "Mesh OK." log.checkMesh
  ! grep -Eq "Failed [1-9][0-9]* mesh checks?" log.checkMesh
  if test -d postProcessing; then mv postProcessing meshCheckSets; fi
elif [[ "$RUN" == steady17-tetra-* ]]; then
  command -v gmshToFoam
  surfaceCheck -checkSelfIntersection constant/triSurface/assembly.stl > log.surfaceCheck 2>&1
  grep -q "Surface is closed" log.surfaceCheck
  grep -q "Surface is not self-intersecting" log.surfaceCheck
  gmshToFoam alternative.msh > log.gmshToFoam 2>&1
  # Conversion only; no CFD or wall-layer qualification on the tetrahedral pilot.
  checkMesh -allTopology -allGeometry -writeSets vtk > log.tetraCheck 2>&1
  grep -q "Mesh OK." log.tetraCheck
  ! grep -Eq "Failed [1-9][0-9]* mesh checks?" log.tetraCheck
elif [[ "$RUN" == steady17-layers-* ]]; then
  test -f core-ranks.tar
  rm -rf meshDiagnostics/layers
  rm -rf processor[0-9]*
  tar -xf core-ranks.tar
  timed mpirun --oversubscribe -np 4 snappyHexMesh -parallel -overwrite > log.snappyHexMesh 2>&1
  rm -rf constant/polyMesh
  timed reconstructParMesh -constant > log.layerReconstruct 2>&1
  checkMesh -allTopology -allGeometry -writeSets vtk > log.checkMesh 2>&1
  mkdir -p meshDiagnostics/layers
  if test -d constant/polyMesh/sets; then cp -r constant/polyMesh/sets meshDiagnostics/layers/sets; fi
  if test -d postProcessing; then mv postProcessing meshDiagnostics/layers/postProcessing; fi
  grep -q "Mesh OK." log.checkMesh
  ! grep -Eq "Failed [1-9][0-9]* mesh checks?" log.checkMesh
else
  echo "Unknown adaptive stage $RUN" >&2
  exit 2
fi



