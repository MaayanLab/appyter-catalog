#!/usr/bin/env bash
# Local kubernetes deployment of the appyters catalog with k3d
#
#  deploy/k3d/dev.sh up                         create the k3d cluster (traefik ingress on :$K3D_HTTP_PORT)
#  deploy/k3d/dev.sh platform                   build & install the platform (catalog ui, registry, orchestrator, postgres, s3)
#  deploy/k3d/dev.sh appyter <name> [namespace] build & install an appyter (by its appyter.json name or directory)
#  deploy/k3d/dev.sh uninstall <name> [namespace]
#  deploy/k3d/dev.sh down                       delete the cluster
#
# The catalog is served at http://appyters.localhost[:$K3D_HTTP_PORT]/
#
# APPYTER_SRC=/path/to/appyter installs a local checkout of the appyter library into the orchestrator
#  & appyter images instead of the version they pin (for developing appyter itself)
set -euo pipefail
cd "$(dirname "$0")/../.."

CLUSTER="${K3D_CLUSTER:-appyters}"
HTTP_PORT="${K3D_HTTP_PORT:-80}"
HOST="${APPYTERS_HOST:-appyters.localhost}"
export PLATFORM_NAMESPACE="${PLATFORM_NAMESPACE:-appyters}"
# images are built as they would be for production, then imported into the cluster
export DOCKER_REGISTRY=maayanlab
export PLATFORM_VALUES=deploy/k3d/platform.yaml
export APPYTER_VALUES=deploy/k3d/appyter.yaml
# shellcheck source=deploy/appyters.sh
source deploy/appyters.sh

public_url() {
  if [ "${HTTP_PORT}" = "80" ]; then echo "http://${HOST}"; else echo "http://${HOST}:${HTTP_PORT}"; fi
}

import() {
  k3d image import --cluster "${CLUSTER}" --mode direct "$@"
}

APPYTER_WHEEL_DIR=""
# install the local appyter library ($APPYTER_SRC) into an image:
#  overlay <image> <user to install as> <install command> <user to run as>
overlay() {
  local image="$1" install_user="$2" install="$3" run_user="$4"
  [ -n "${APPYTER_SRC:-}" ] || return 0
  if [ -z "${APPYTER_WHEEL_DIR}" ]; then
    APPYTER_WHEEL_DIR="$(mktemp -d)"
    (cd "${APPYTER_SRC}" && uv build --wheel -o "${APPYTER_WHEEL_DIR}")
  fi
  docker build -t "${image}" --build-arg BASE="${image}" -f - "${APPYTER_WHEEL_DIR}" <<DOCKERFILE
ARG BASE
FROM \${BASE}
USER root
COPY --chmod=644 *.whl /tmp/
USER ${install_user}
RUN ${install} /tmp/appyter-*.whl
USER root
RUN rm -f /tmp/appyter-*.whl
USER ${run_user}
DOCKERFILE
}

cmd_up() {
  k3d cluster create "${CLUSTER}" --port "${HTTP_PORT}:80@loadbalancer" --wait
  cmd_dns
  cmd_traefik
}

# the public host (e.g. example file urls, which executions download) must also resolve inside
#  the cluster, as it does in production, so we point it at the ingress controller
cmd_dns() {
  kubectl apply -f - <<YAML
apiVersion: v1
kind: ConfigMap
metadata:
  name: coredns-custom
  namespace: kube-system
data:
  appyters.override: |
    rewrite name ${HOST} traefik.kube-system.svc.cluster.local
YAML
  kubectl rollout restart -n kube-system deploy/coredns
  kubectl rollout status -n kube-system deploy/coredns --timeout=120s
}

# allow ExternalName services (the platform's storageProxy) like production
cmd_traefik() {
  kubectl apply -f - <<YAML
apiVersion: helm.cattle.io/v1
kind: HelmChartConfig
metadata:
  name: traefik
  namespace: kube-system
spec:
  valuesContent: |
    providers:
      kubernetesIngress:
        allowExternalNameServices: true
YAML
}

cmd_down() {
  k3d cluster delete "${CLUSTER}"
}

cmd_platform() {
  local component d
  cmd_platform-build
  overlay "$(platform_image orchestrator)" root "pip install --no-cache-dir --no-deps --force-reinstall" 65534:65534
  for component in "${PLATFORM_IMAGES[@]}"; do import "$(platform_image "${component}")"; done
  cmd_platform-deploy --set host="${HOST}"
  # images keep their tag when rebuilt, so restart the deployments to pick up rebuilt ones
  for d in appyters-catalog appyters-registry appyters-orchestrator appyters-postgrest; do
    kubectl rollout restart -n "${PLATFORM_NAMESPACE}" "deploy/${d}"
    kubectl rollout status -n "${PLATFORM_NAMESPACE}" "deploy/${d}" --timeout=5m
  done
}

cmd_appyter() {
  local appyter="$1" image secret
  export NAMESPACE="${2:-${PLATFORM_NAMESPACE}}"
  image="$(cmd_image "${appyter}")"
  cmd_build "${appyter}"
  overlay "${image}" ubuntu "uv pip install --python /home/ubuntu/.venv/bin/python --no-deps --reinstall" ubuntu
  import "${image}"
  # executions write to the platform's (development) s3
  secret="$(kubectl get secret -n "${PLATFORM_NAMESPACE}" appyters-s3 -o jsonpath='{.data.S3_SECRET_KEY}' | base64 -d)"
  cmd_deploy "${appyter}" \
    --set host="${HOST}" \
    --set publicUrl="$(public_url)" \
    --set-string dataDir.value="s3://storage/appyters/#?key=access&secret=${secret}&client_kwargs.endpoint_url=http://appyters-s3.${PLATFORM_NAMESPACE}.svc:9000" \
    --set execution.orchestrator="http://appyters-orchestrator.${PLATFORM_NAMESPACE}.svc:5000" \
    --set postgrestUrl="http://appyters-postgrest.${PLATFORM_NAMESPACE}.svc:3000" \
    --set-string podAnnotations.image-id="$(docker image inspect -f '{{.Id}}' "${image}")"
}

cmd_uninstall() {
  local dir namespace="${2:-${PLATFORM_NAMESPACE}}"
  dir="$(appyter_dir "$1")"
  helm uninstall "$(release_name "$(appyter_name "${dir}")")" --namespace "${namespace}" --wait
}

cmd="${1:-}"; shift || true
case "${cmd}" in
  up|down|dns|traefik|platform|appyter|uninstall) "cmd_${cmd}" "$@" ;;
  *) sed -n '2,10p' "$0"; exit 1 ;;
esac
