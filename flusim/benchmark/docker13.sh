set -eu
for flavor in dev default; do
  image="opencfd/openfoam-$flavor:2606"
  if docker pull "$image"; then break; fi
done
docker image inspect "$image" --format '{{index .RepoDigests 0}}'
docker run --rm --entrypoint /bin/bash -e HOSTID="$(id -u)" -v "$PWD:/study" -w /study "$image" -c '
  set -e
  if ! id -nu "$HOSTID"; then useradd -m -u "$HOSTID" runner13; fi
  exec runuser -u "$(id -nu "$HOSTID")" -- bash run13.sh
'

