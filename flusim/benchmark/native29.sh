#!/bin/bash
set -eo pipefail
source /usr/lib/openfoam/openfoam2606/etc/bashrc
set -eo pipefail
export DEBIAN_FRONTEND=noninteractive
mkdir -p /study/native29
exec > >(tee /study/native29/driver.log) 2>&1
if ! test -d "$FOAM_TUTORIALS/incompressible/overPimpleDyMFoam/twoSimpleRotors"; then
  apt-get -o Acquire::Retries=3 update
  apt-get install -y --no-install-recommends openfoam2606-tutorials
fi
src=$(find /usr/lib/openfoam /usr/share -type d -path '*/overPimpleDyMFoam/twoSimpleRotors' -print -quit)
test -n "$src"
cp -r "$src" /tmp/rotors29
cd /tmp/rotors29
trap 'find . -type f \( -name "log.*" -o -name "Allrun*" -o -name "controlDict" \) -exec cp --parents {} /study/native29/ \;' EXIT
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 OMPI_MCA_rmaps_base_oversubscribe=1
command -v overPimpleDyMFoam
test -f Allrun
cat Allrun
# Bound the stock tutorial to 20 initial steps for commissioning.
while read -r f; do
  if grep -q 'overPimpleDyMFoam' "$f"; then
    dt=$(foamDictionary "$f" -entry deltaT -value)
    end=$(awk -v dt="$dt" 'BEGIN {if(dt<=0)exit 1;print 20*dt}')
    foamDictionary "$f" -entry endTime -set "$end"
    foamDictionary "$f" -entry stopAt -set endTime
  fi
done < <(find . -name controlDict)
bash ./Allrun
log=$(find . -type f -name 'log.overPimpleDyMFoam*' -size +0c -print -quit)
test -n "$log"
tail -60 "$log"
grep -Eq '^End[[:space:]]*$' "$log"
grep -Eiq 'interpolated[[:space:]]*:[[:space:]]*[1-9]' "$log"
test "$(grep -c '^Time = ' "$log")" -ge 2
if grep -Eiq 'FOAM FATAL|orphan(s| cells)?[[:space:]]*:[[:space:]]*[1-9]|(^|[[:space:]])(nan|inf)([[:space:]]|$)' "$log"; then exit 1; fi
printf '{"nativeSmokePassed":true,"vehicleQualified":false,"scope":"OpenFOAM twoSimpleRotors solver and interpolation smoke test"}\n' >/study/native29/overset29.json
