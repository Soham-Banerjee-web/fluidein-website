#!/usr/bin/env bash
# Build a diagnostic variant directly from the installed OpenCFD v2606 source.
# The upstream tree and system solver stay untouched.
set -eo pipefail
export DEBIAN_FRONTEND=noninteractive
bash build35.sh
set +e
source /usr/lib/openfoam/openfoam2606/etc/bashrc
set -e
test "$WM_PROJECT_VERSION" = v2606
src="$FOAM_SOLVERS/incompressible/pimpleFoam/overPimpleDyMFoam"
if ! test -s "$src/pEqn.H"; then
    apt-get install -y --no-install-recommends openfoam2606-source
fi
test -s "$src/pEqn.H"
cp -r "$src" /tmp/flusim36
cd /tmp/flusim36
sha256sum pEqn.H UEqn.H overPimpleDyMFoam.C | tee /study/upstream36.sha256
sed -i 's|^EXE[[:space:]]*=.*|EXE = /study/flusimFoam36|' Make/files
sed -i "s| -I\.\. | -I$src/.. |" Make/options
test "$(grep -c 'rAU\*fvc::reconstruct((pEqn.flux())/rAUf)' pEqn.H)" = 1
test "$(grep -c 'phi = phiHbyA - pEqn.flux();' pEqn.H)" = 1
# Use the same Gauss pressure operator in the predictor, corrector and
# independent force balance. Keep the pressure-equation face flux unchanged.
sed -i '/phi = phiHbyA - pEqn.flux();/c\        #include "projection36.H"' pEqn.H
sed -i 's|rAU\*fvc::reconstruct((pEqn.flux())/rAUf)|rAU*fvc::grad(p)|' pEqn.H
cp /study/projection36.H .
grep -q 'rAU\*fvc::grad(p)' pEqn.H
# Verify installed names for optional overset pressure controls.
grep -nE 'zoneId|fluxCorrection|massCorrection|[Mm]ass[Cc]orrect' "$FOAM_SRC/overset/lnInclude/oversetFvPatchField.C" "$FOAM_SRC/overset/lnInclude/readOversetDyMControls.H" || true
wmake
test -s /study/flusimFoam36
