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
bash /study/probe36.sh > /study/upstream36.sha256
sha256sum -c /study/upstream36.sha256
sed -i 's|^EXE[[:space:]]*=.*|EXE = /study/flusimFoam36|' Make/files
sed -i "s| -I\.\. | -I$src/.. |" Make/options
test "$(grep -c 'rAU\*fvc::reconstruct((pEqn.flux())/rAUf)' pEqn.H)" = 1
test "$(grep -c 'phi = phiHbyA - pEqn.flux();' pEqn.H)" = 1
# Use the same Gauss pressure operator in the predictor, corrector and
# independent force balance. Keep the pressure-equation face flux unchanged.
sed -i '/phi = phiHbyA - pEqn.flux();/c\        #include "projection36.H"' pEqn.H
sed -i 's|rAU\*fvc::reconstruct((pEqn.flux())/rAUf)|rAU*fvc::grad(p)|' pEqn.H
cp /study/projection36.H /study/fixed36.H /study/constraint36.H /study/harmonic36.H .
sed -i '/#include "fvCFD.H"/a\#include "harmonic36.H"' overPimpleDyMFoam.C
test "$(grep -c 'runTime.write();' overPimpleDyMFoam.C)" = 1
sed -i '/runTime.write();/i\        #include "fixed36.H"' overPimpleDyMFoam.C
grep -q 'rAU\*fvc::grad(p)' pEqn.H
wmake
test -s /study/flusimFoam36
