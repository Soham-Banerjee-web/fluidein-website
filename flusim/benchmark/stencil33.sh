#!/usr/bin/env bash
# Run in the pinned OpenFOAM environment. Build a separate mesh-only executable.
set -eo pipefail
export DEBIAN_FRONTEND=noninteractive
if ! test -f /usr/lib/openfoam/openfoam2606/src/overset/lnInclude/cellCellStencilObject.H; then
    apt-get -o Acquire::Retries=2 update
    apt-get -o Acquire::Retries=2 install -y --no-install-recommends openfoam2606-dev build-essential
fi
set +e
source /usr/lib/openfoam/openfoam2606/etc/bashrc
set -e
mkdir -p /tmp/stencil33/Make
cp stencil33.C /tmp/stencil33/
cd /tmp/stencil33
printf 'stencil33.C\n\nEXE = /tmp/stencilProbe33\n' > Make/files
cat >Make/options <<'MAKE'
EXE_INC = -I$(LIB_SRC)/finiteVolume/lnInclude -I$(LIB_SRC)/meshTools/lnInclude -I$(LIB_SRC)/overset/lnInclude -I$(LIB_SRC)/dynamicMesh/lnInclude -I$(LIB_SRC)/dynamicFvMesh/lnInclude

EXE_LIBS = -loverset -ldynamicFvMesh -ldynamicMesh -lfiniteVolume -lmeshTools
MAKE
wmake
cd /study/vehicle33
echo 'oversetInterpolation { method inverseDistance; searchBoxDivisions (320 192 192); }' >>system/fvSchemes
/tmp/stencilProbe33 2>&1 | tee log.stencil

