#!/usr/bin/env bash
# Run in the pinned OpenFOAM environment. Build the serial audit library, not a solver.
set -eo pipefail
export DEBIAN_FRONTEND=noninteractive
if ! test -f /usr/lib/openfoam/openfoam2606/src/overset/lnInclude/cellCellStencilObject.H; then
    apt-get -o Acquire::Retries=2 update
    apt-get -o Acquire::Retries=2 install -y --no-install-recommends openfoam2606-dev build-essential
fi
set +e
source /usr/lib/openfoam/openfoam2606/etc/bashrc
set -e
mkdir -p /tmp/track35/Make
cp track35.C /tmp/track35/
cd /tmp/track35
printf 'track35.C\n\nLIB = /study/libFlusim35\n' > Make/files
cat >Make/options <<'MAKE'
LIB_INC = -I$(LIB_SRC)/finiteVolume/lnInclude -I$(LIB_SRC)/meshTools/lnInclude -I$(LIB_SRC)/overset/lnInclude -I$(LIB_SRC)/dynamicMesh/lnInclude -I$(LIB_SRC)/dynamicFvMesh/lnInclude
EXE_INC = $(LIB_INC)
LIB_LIBS = -loverset -ldynamicFvMesh -ldynamicMesh -lfiniteVolume -lmeshTools
MAKE
wmake libso
test -s /study/libFlusim35.so
command -v overPimpleDyMFoam
command -v moveDynamicMesh
