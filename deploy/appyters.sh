#!/usr/bin/env bash
# Build, publish & deploy the appyters catalog on kubernetes (see docs/catalog-deployment.md)
#
#  deploy/appyters.sh build <appyter>             build an appyter's image (its own Dockerfile + compose/catalog.Dockerfile)
#  deploy/appyters.sh push <appyter>              push it to $DOCKER_REGISTRY (as <version> & latest)
#  deploy/appyters.sh deploy <appyter>            helm upgrade --install it (charts/appyter)
#  deploy/appyters.sh image <appyter>             print its image name
#  deploy/appyters.sh platform-build              build the platform images (catalog ui, registry, orchestrator, postgres, postgrest, s3)
#  deploy/appyters.sh platform-push               push them to $DOCKER_REGISTRY
#  deploy/appyters.sh platform-deploy             helm upgrade --install the platform (charts/appyters-platform)
#  deploy/appyters.sh db-restore <dump> --yes     replace the platform database with a dump (pg_dump -Fc or sql)
#
# <appyter> is its directory (appyters/<dir>) or its appyter.json name.
#
# Environment:
#  DOCKER_REGISTRY      image registry/organization (default: maayanlab)
#  NAMESPACE            namespace appyters are deployed to (default: appyters)
#  PLATFORM_NAMESPACE   namespace the platform is deployed to (default: appyters)
#  APPYTER_VALUES       values for every appyter (default: deploy/values/appyter.yaml),
#                        deploy/values/appyters/<name>.yaml is added for a specific appyter if it exists
#  PLATFORM_VALUES      values for the platform (default: deploy/values/platform.yaml)
#  HELM_ARGS            additional helm arguments (e.g. "--kube-context prod")
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

DOCKER_REGISTRY="${DOCKER_REGISTRY:-maayanlab}"
NAMESPACE="${NAMESPACE:-appyters}"
PLATFORM_NAMESPACE="${PLATFORM_NAMESPACE:-appyters}"
APPYTER_VALUES="${APPYTER_VALUES:-deploy/values/appyter.yaml}"
PLATFORM_VALUES="${PLATFORM_VALUES:-deploy/values/platform.yaml}"
PLATFORM_VERSION="$(tr -d '[:space:]' < VERSION)"
PLATFORM_IMAGES=(catalog registry orchestrator postgres postgrest s3)
PYTHON="${PYTHON:-python3}"
read -r -a HELM_ARGS <<< "${HELM_ARGS:-}"

json_field() {
  "${PYTHON}" -c 'import json,sys; print(json.load(open(sys.argv[1]))[sys.argv[2]])' "$1" "$2"
}

# appyters/<dir> or the appyter's name => appyters/<dir>
appyter_dir() {
  local appyter="${1%/}" f
  if [ -f "${appyter}/appyter.json" ]; then echo "${appyter}"; return 0; fi
  if [ -f "appyters/${appyter}/appyter.json" ]; then echo "appyters/${appyter}"; return 0; fi
  for f in appyters/*/appyter.json; do
    if [ "$(json_field "$f" name)" = "${appyter}" ]; then dirname "$f"; return 0; fi
  done
  echo "appyter ${appyter} not found" >&2; return 1
}

appyter_name() { json_field "$1/appyter.json" name; }
appyter_version() { json_field "$1/appyter.json" version; }
appyter_repository() { echo "${DOCKER_REGISTRY}/appyter-$(appyter_name "$1" | tr '[:upper:]' '[:lower:]')"; }
appyter_image() { echo "$(appyter_repository "$1"):$(appyter_version "$1")"; }

# helm release names are limited to 53 characters
release_name() {
  echo "appyter-$(echo "$1" | tr '[:upper:]_.' '[:lower:]--')" | cut -c1-53 | sed 's/-*$//'
}

require_values() {
  [ -f "$1" ] || { echo "$1 not found, create it from $2" >&2; exit 1; }
}

cmd_image() {
  appyter_image "$(appyter_dir "$1")"
}

cmd_build() {
  local dir image created updated
  dir="$(appyter_dir "$1")"
  image="$(appyter_image "${dir}")"
  read -r created updated < <(cd compose && "${PYTHON}" -c 'import sys; from git_timestamps import git_timestamps; t = git_timestamps(sys.argv[1]); print(t["creation_timestamp"] or "-", t["update_timestamp"] or "-")' "../${dir}")
  docker build -t "${image}-base" "${dir}"
  docker build -f compose/catalog.Dockerfile \
    --build-arg BASE="${image}-base" \
    --build-arg CATALOG_CREATION_TIMESTAMP="${created#-}" \
    --build-arg CATALOG_UPDATE_TIMESTAMP="${updated#-}" \
    -t "${image}" .
}

# pushes <version> & latest (the catalog's "running appyters" instructions use either)
cmd_push() {
  local dir
  dir="$(appyter_dir "$1")"
  docker push "$(appyter_image "${dir}")"
  docker tag "$(appyter_image "${dir}")" "$(appyter_repository "${dir}"):latest"
  docker push "$(appyter_repository "${dir}"):latest"
}

# the registry digest of an appyter's pushed image (from the local image, or the registry), empty if unknown
appyter_digest() {
  local image digest
  image="$(appyter_image "$1")"
  digest="$(docker image inspect --format '{{range .RepoDigests}}{{println .}}{{end}}' "${image}" 2>/dev/null \
    | grep -E "(^|/)$(appyter_repository "$1")@" | head -n1 | cut -d@ -f2 || true)"
  if [ -z "${digest}" ]; then
    digest="$(docker buildx imagetools inspect --format '{{.Manifest.Digest}}' "${image}" 2>/dev/null || true)"
  fi
  echo "${digest}"
}

cmd_deploy() {
  local dir name digest values=()
  dir="$(appyter_dir "$1")"
  name="$(appyter_name "${dir}")"
  # deployed by digest so that a rebuilt image (with the same version tag) is rolled out
  digest="$(appyter_digest "${dir}")"
  [ -n "${digest}" ] || echo "warning: the digest of $(appyter_image "${dir}") is unknown, a rebuilt image with the same tag won't be rolled out" >&2
  require_values "${APPYTER_VALUES}" deploy/values/appyter.example.yaml
  values+=(-f "${APPYTER_VALUES}")
  [ -f "deploy/values/appyters/${name}.yaml" ] && values+=(-f "deploy/values/appyters/${name}.yaml")
  helm upgrade --install "$(release_name "${name}")" charts/appyter \
    --namespace "${NAMESPACE}" --create-namespace \
    "${values[@]}" \
    --set name="${name}" \
    --set image.repository="$(appyter_repository "${dir}")" \
    --set-string image.tag="$(appyter_version "${dir}")" \
    --set-string image.digest="${digest}" \
    --wait --timeout 15m \
    "${HELM_ARGS[@]}" "${@:2}"
}

platform_image() { echo "${DOCKER_REGISTRY}/appyters-$1:${PLATFORM_VERSION}"; }

cmd_platform-build() {
  local component
  (cd app && npm ci --no-audit --no-fund && npm run build)
  for component in "${PLATFORM_IMAGES[@]}"; do
    case "${component}" in
      catalog) docker build -t "$(platform_image catalog)" app ;;
      *) docker build -t "$(platform_image "${component}")" "deploy/${component}" ;;
    esac
  done
}

cmd_platform-push() {
  local component
  for component in "${PLATFORM_IMAGES[@]}"; do
    docker push "$(platform_image "${component}")"
  done
}

cmd_platform-deploy() {
  local component values=() images=()
  require_values "${PLATFORM_VALUES}" deploy/values/platform.example.yaml
  values+=(-f "${PLATFORM_VALUES}")
  for component in "${PLATFORM_IMAGES[@]}"; do
    images+=(--set "${component}.image.repository=${DOCKER_REGISTRY}/appyters-${component}")
    images+=(--set-string "${component}.image.tag=${PLATFORM_VERSION}")
  done
  helm upgrade --install appyters charts/appyters-platform \
    --namespace "${PLATFORM_NAMESPACE}" --create-namespace \
    "${values[@]}" \
    "${images[@]}" \
    --wait --timeout 10m \
    "${HELM_ARGS[@]}" "$@"
}

# replace the platform's database with a dump (pg_dump -Fc or plain sql), e.g. of a previous deployment,
#  user accounts (keycloak) are included as they're stored in the same database
cmd_db-restore() {
  local dump="$1" ns="${PLATFORM_NAMESPACE}" d
  [ -f "${dump}" ] || { echo "dump ${dump} not found" >&2; exit 1; }
  if [ "${2:-}" != "--yes" ]; then
    echo "this replaces the database of the platform in namespace ${ns} with ${dump}, rerun with --yes to proceed" >&2
    exit 1
  fi
  local pod=(kubectl exec -i -n "${ns}" appyters-postgres-0 --)
  local remote=/var/lib/postgresql/restore.dump
  # long-lived streams through kubectl exec are fragile, so the dump is uploaded in chunks (to the database's
  #  volume), verified, and restored inside the pod
  local chunks
  chunks="$(mktemp -d)"
  split -b 64M "${dump}" "${chunks}/chunk."
  "${pod[@]}" rm -f "${remote}"
  for d in "${chunks}"/chunk.*; do
    "${pod[@]}" sh -c "cat >> ${remote}" < "${d}"
  done
  rm -rf "${chunks}"
  if [ "$(sha256sum < "${dump}" | cut -d' ' -f1)" != "$("${pod[@]}" sh -c "sha256sum < ${remote}" | cut -d' ' -f1)" ]; then
    echo "upload of ${dump} failed (checksum mismatch)" >&2; exit 1
  fi
  # nothing may use the database while it's replaced
  local stopped=()
  for d in appyters-postgrest appyters-keycloak; do
    if kubectl get -n "${ns}" "deploy/${d}" >/dev/null 2>&1; then
      kubectl scale -n "${ns}" "deploy/${d}" --replicas=0
      stopped+=("${d}")
    fi
  done
  for d in "${stopped[@]}"; do kubectl rollout status -n "${ns}" "deploy/${d}" --timeout=5m; done
  "${pod[@]}" psql -v ON_ERROR_STOP=1 -U appyters postgres -c 'drop database if exists appyters with (force)' -c 'create database appyters owner appyters'
  local restore
  if [ "$(head -c 5 "${dump}")" = "PGDMP" ]; then
    # the database roles (guest, standard, admin) already exist (deploy/postgres/migrations),
    #  errors about objects which already exist (e.g. the public schema) are reported but not fatal
    restore="pg_restore -U appyters -d appyters --no-owner --role=appyters ${remote}"
  else
    restore="psql -q -U appyters appyters -f ${remote}"
  fi
  "${pod[@]}" sh -c "rm -f ${remote}.log ${remote}.exit; setsid nohup sh -c '${restore} > ${remote}.log 2>&1; echo \$? > ${remote}.exit' > /dev/null 2>&1 &"
  until "${pod[@]}" test -f "${remote}.exit"; do sleep 10; done
  "${pod[@]}" cat "${remote}.log"
  if [ "$("${pod[@]}" cat "${remote}.exit")" != "0" ]; then
    echo "the restore reported errors (see above), review them before continuing" >&2
  fi
  "${pod[@]}" rm -f "${remote}" "${remote}.log" "${remote}.exit"
  # migrations newer than the dump
  "${pod[@]}" psql -v ON_ERROR_STOP=1 -U appyters appyters < deploy/postgres/migrations/07_jwt_claims/up.sql
  for d in "${stopped[@]}"; do kubectl scale -n "${ns}" "deploy/${d}" --replicas=1; done
  for d in "${stopped[@]}"; do kubectl rollout status -n "${ns}" "deploy/${d}" --timeout=15m; done
}

# allow sourcing for the helpers (deploy/k3d/dev.sh)
if [ "${BASH_SOURCE[0]}" = "$0" ]; then
  cmd="${1:-}"; shift || true
  case "${cmd}" in
    build|push|deploy|image)
      [ $# -ge 1 ] || { echo "usage: $0 ${cmd} <appyter>" >&2; exit 1; }
      "cmd_${cmd}" "$@" ;;
    platform-build|platform-push|platform-deploy|db-restore) "cmd_${cmd}" "$@" ;;
    *) sed -n '2,23p' "$0"; exit 1 ;;
  esac
fi
