#!/usr/bin/env bash
# Read-only source layout check in the development image
set -e
source /usr/lib/openfoam/openfoam2606/etc/bashrc || true
test "$WM_PROJECT_VERSION" = v2606
cd "$FOAM_SOLVERS/incompressible/pimpleFoam/overPimpleDyMFoam"
sha256sum pEqn.H UEqn.H overPimpleDyMFoam.C
