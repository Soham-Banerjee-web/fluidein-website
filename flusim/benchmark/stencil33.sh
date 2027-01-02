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
if [[ "$TRIAL33" == trace34 || "$TRIAL33" == collar34 ]]; then
    echo 'oversetInterpolation { method inverseDistance; searchBox (-1.26 -.43 -.30) (1.26 .43 .40); searchBoxDivisions (1260 430 350); }' >>system/fvSchemes
    sed -i 's/endTime 0;/endTime 1;/' system/controlDict
    mkdir -p 1
    cp 0/zoneID 1/
    /tmp/stencilProbe33 -tracePair -debug-switch inverseDistance=3 2>&1 | tee log.stencil
elif [[ "$TRIAL33" == pairs33 ]]; then
    for name in part_rudder part_elevator part_aileron_port part_aileron_starboard; do
        (
        cd "pairs/$name"
        echo 'oversetInterpolation { method inverseDistance; searchBox (-1.26 -.43 -.30) (1.26 .43 .40); searchBoxDivisions (1260 430 350); }' >>system/fvSchemes
        sed -i 's/endTime 0;/endTime 1;/' system/controlDict
        mkdir -p 1
        cp 0/zoneID 1/
        rc=0
        checkMesh -allGeometry -allTopology >log.mesh 2>&1 || rc=$?
        if [[ "$rc" == 0 ]] && grep -q 'Mesh OK' log.mesh; then
            timeout -k 15s 125s /tmp/stencilProbe33 -tracePair -debug-switch inverseDistance=3 > log.stencil 2>&1 || rc=$?
        else
            rc=1
        fi
        echo "$rc" >status
        echo "PAIRS33 $name status $rc"
        tail -15 log.stencil || tail -15 log.mesh
        )
    done
elif [[ "$TRIAL33" == weights33 ]]; then
    cp system/fvSchemes /tmp/unaltered
    mkdir -p trials
    for name in tracking local volume; do
        case "$name" in
            local) opt='method inverseDistance; searchBox (-1.26 -.43 -.30) (1.26 .43 .40); searchBoxDivisions (1260 430 350);' ;;
            tracking) opt='method trackingInverseDistance; searchBoxDivisions ((320 192 192) (160 64 130) (160 270 68) (160 120 64) (160 120 64));' ;;
            volume) opt='method cellVolumeWeight;' ;;
        esac
        mkdir -p "trials/$name"
        cp /tmp/unaltered system/fvSchemes
        echo "oversetInterpolation { $opt }" >>system/fvSchemes
        cp system/fvSchemes "trials/$name/"
        debug=()
        if [[ "$name" == local ]]; then debug=(-debug-switch inverseDistance=1 -debug-switch cellCellStencil=1); fi
        rc=0
        timeout -k 15s 150s /tmp/stencilProbe33 "${debug[@]}" > "trials/$name/log.stencil" 2>&1 || rc=$?
        echo "$rc" >"trials/$name/status"
        echo "TRIAL33 $name status $rc"
        tail -22 "trials/$name/log.stencil"
        for p in native33.mask native33.donors; do
            if test -f "$p"; then mv "$p" "trials/$name/"; fi
        done
    done
    cp /tmp/unaltered system/fvSchemes
elif [[ "$TRIAL33" == band33 ]]; then
    echo 'oversetInterpolation { method inverseDistance; searchBox (-1.26 -.43 -.30) (1.26 .43 .40); searchBoxDivisions (1260 430 350); }' >>system/fvSchemes
    /tmp/stencilProbe33 -debug-switch inverseDistance=1 2>&1 | tee log.stencil
else
    echo 'oversetInterpolation { method inverseDistance; searchBoxDivisions (320 192 192); }' >>system/fvSchemes
    /tmp/stencilProbe33 2>&1 | tee log.stencil
fi
