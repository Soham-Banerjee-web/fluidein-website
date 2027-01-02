#!/usr/bin/env bash
set -eo pipefail
export DEBIAN_FRONTEND=noninteractive
apt-get -o Acquire::Retries=2 update >/dev/null
apt-cache search '^openfoam2606' 
apt-get install -y --no-install-recommends openfoam2606-dev build-essential >/dev/null
source /usr/lib/openfoam/openfoam2606/etc/bashrc || true
echo "SOURCE36 $WM_PROJECT_VERSION $FOAM_SOLVERS"
if ! test -e "$FOAM_SOLVERS/incompressible/pimpleFoam/overPimpleDyMFoam/pEqn.H" && apt-cache show openfoam2606-source >/dev/null 2>&1; then
    apt-get install -y --no-install-recommends openfoam2606-source >/dev/null
fi
find /usr/lib/openfoam -name 'overPimpleDyMFoam*' -o -name '*.tar.xz'
src="$FOAM_SOLVERS/incompressible/pimpleFoam/overPimpleDyMFoam"
if test -f "$src/pEqn.H"; then
    for f in pEqn.H UEqn.H createFields.H overPimpleDyMFoam.C Make/options; do
        echo "SOURCE36 FILE $f"
        grep -vE '^ *(//|$)' "$src/$f" | head -200
    done
fi
test -e "$src/pEqn.H"
