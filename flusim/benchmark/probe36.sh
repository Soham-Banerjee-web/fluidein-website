#!/usr/bin/env bash
# Refuse silent upstream equation changes. Sources are supplied by OpenCFD.
set -eo pipefail
test "$WM_PROJECT_VERSION" = v2606
cat <<'SHAS'
3f14bf0ba3266666b41e3488f6734db242ad3b458845df8ea621a75266de439b  pEqn.H
c7c4c617a198da7a8cdda1eddbb34c78810845ab50b8fa9c45b01421ba2a0bf4  UEqn.H
9f4d1d50f6a39555c4d8c3a11edf4aeba130c6988db108da8f1687f083f83e21  overPimpleDyMFoam.C
SHAS
