set -eu
image="opencfd/openfoam-run:2606@sha256:4229997e74defb81548222d511b8e3b95b98305e5df41b8e88b031813fe47eeb"
docker run --rm -e RUN -e FLOW --entrypoint /bin/bash -e HOSTID="$(id -u)" -v "$PWD:/study" -w /study "$image" -c '
  set -e
  cat /etc/os-release
  dpkg -l | grep openfoam
  ls /etc/apt/sources.list.d
  export DEBIAN_FRONTEND=noninteractive
  if [[ "$RUN" != mesh-* && "$RUN" != vp-*-disk-* && "$RUN" != steady-* && "$RUN" != steady16-* && "$RUN" != steady17-* ]] && [ ! -x /usr/lib/openfoam/openfoam2606/wmake/wmake ]; then
    ready=0
    for delay in 0 30 90 180 300; do
      sleep "$delay"
      if apt-get -o Acquire::Retries=3 -o APT::Update::Error-Mode=any update &&
         apt-get -o Acquire::Retries=3 install -y --no-install-recommends openfoam2606-dev build-essential; then
        ready=1
        break
      fi
      echo "Dependency mirror not ready; will retry without disabling package checks"
    done
    test "$ready" = 1
  fi
  if ! id -nu "$HOSTID"; then useradd -m -u "$HOSTID" runner13; fi
  exec runuser -u "$(id -nu "$HOSTID")" -- bash run13.sh
'

