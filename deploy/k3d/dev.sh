#!/usr/bin/env bash
# Local kubernetes deployment of the appyters catalog with k3d
#
#  deploy/k3d/dev.sh up                         create the k3d cluster (traefik ingress on :$K3D_HTTP_PORT)
#  deploy/k3d/dev.sh platform                   build & install the platform (catalog ui, registry, postgres, s3)
#  deploy/k3d/dev.sh appyter <name> [namespace] build & install an appyter (by its appyter.json name)
#  deploy/k3d/dev.sh uninstall <name> [namespace]
#  deploy/k3d/dev.sh down                       delete the cluster
#
# The catalog is served at http://appyters.localhost[:$K3D_HTTP_PORT]/
set -euo pipefail
cd "$(dirname "$0")/../.."

CLUSTER="${K3D_CLUSTER:-appyters}"
HTTP_PORT="${K3D_HTTP_PORT:-80}"
HOST="${APPYTERS_HOST:-appyters.localhost}"
PLATFORM_NAMESPACE="${PLATFORM_NAMESPACE:-appyters}"
TAG=dev
PYTHON="${PYTHON:-python3}"

public_url() {
  if [ "${HTTP_PORT}" = "80" ]; then echo "http://${HOST}"; else echo "http://${HOST}:${HTTP_PORT}"; fi
}

import() {
  k3d image import --cluster "${CLUSTER}" --mode direct "$@"
}

cmd_up() {
  k3d cluster create "${CLUSTER}" --port "${HTTP_PORT}:80@loadbalancer" --wait
}

cmd_down() {
  k3d cluster delete "${CLUSTER}"
}

cmd_platform() {
  (cd app && npm ci --no-audit --no-fund && npm run build)
  # (the ingress routes /appyters.json to appyters-registry, so any static appyters.json is never served)
  docker build -t maayanlab/appyters-catalog:${TAG} app
  docker build -t maayanlab/appyters-registry:${TAG} deploy/registry
  docker build -t maayanlab/appyters-postgres:${TAG} deploy/postgres
  docker build -t maayanlab/appyters-postgrest:${TAG} deploy/postgrest
  docker build -t maayanlab/appyters-s3:${TAG} deploy/s3
  import maayanlab/appyters-{catalog,registry,postgres,postgrest,s3}:${TAG}
  helm upgrade --install appyters charts/appyters-platform \
    --namespace "${PLATFORM_NAMESPACE}" --create-namespace \
    --set host="${HOST}" \
    --set s3.enabled=true \
    --set catalog.image.tag=${TAG},registry.image.tag=${TAG},postgres.image.tag=${TAG},postgrest.image.tag=${TAG},s3.image.tag=${TAG} \
    --wait --timeout 10m
}

appyter_dir() {
  local name="$1" f
  for f in appyters/*/appyter.json; do
    if [ "$("${PYTHON}" -c 'import json,sys; print(json.load(open(sys.argv[1]))["name"])' "$f")" = "${name}" ]; then
      dirname "$f"; return 0
    fi
  done
  echo "appyter ${name} not found" >&2; return 1
}

release_name() {
  echo "appyter-$(echo "$1" | tr '[:upper:]_.' '[:lower:]--')" | cut -c1-53
}

cmd_appyter() {
  local name="$1" namespace="${2:-${PLATFORM_NAMESPACE}}" dir version image created updated secret data_dir
  dir="$(appyter_dir "${name}")"
  version="$("${PYTHON}" -c 'import json,sys; print(json.load(open(sys.argv[1]))["version"])' "${dir}/appyter.json")"
  image="maayanlab/appyter-$(echo "${name}" | tr '[:upper:]' '[:lower:]')"
  read -r created updated < <(cd compose && "${PYTHON}" -c 'import sys; from git_timestamps import git_timestamps; t = git_timestamps(sys.argv[1]); print(t["creation_timestamp"] or "", t["update_timestamp"] or "")' "../${dir}")
  docker build -t "${image}:${version}-base" "${dir}"
  docker build -f compose/catalog.Dockerfile \
    --build-arg BASE="${image}:${version}-base" \
    --build-arg CATALOG_CREATION_TIMESTAMP="${created}" \
    --build-arg CATALOG_UPDATE_TIMESTAMP="${updated}" \
    -t "${image}:${version}" .
  import "${image}:${version}"
  # executions write to the platform's (development) s3
  secret="$(kubectl get secret -n "${PLATFORM_NAMESPACE}" appyters-s3 -o jsonpath='{.data.S3_SECRET_KEY}' | base64 -d)"
  data_dir="s3://storage/appyters/#?key=access&secret=${secret}&client_kwargs.endpoint_url=http://appyters-s3.${PLATFORM_NAMESPACE}.svc:9000"
  helm upgrade --install "$(release_name "${name}")" charts/appyter \
    --namespace "${namespace}" --create-namespace \
    --set name="${name}" \
    --set image.repository="${image}" \
    --set image.tag="${version}" \
    --set host="${HOST}" \
    --set publicUrl="$(public_url)" \
    --set-string dataDir.value="${data_dir}" \
    --wait --timeout 15m
}

cmd_uninstall() {
  local name="$1" namespace="${2:-${PLATFORM_NAMESPACE}}"
  helm uninstall "$(release_name "${name}")" --namespace "${namespace}" --wait
}

cmd="${1:-}"; shift || true
case "${cmd}" in
  up|down|platform|appyter|uninstall) "cmd_${cmd}" "$@" ;;
  *) sed -n '2,10p' "$0"; exit 1 ;;
esac
