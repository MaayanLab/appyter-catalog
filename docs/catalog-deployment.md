# Appyter Catalog Deployment Guide

## Who is this for?
This is meant for deploying the whole catalog, not for any single appyter.

For deploying or creating a single appyter,
- If the appyter is in the catalog you can use the [Run Locally](https://appyters.maayanlab.cloud/#/running-appyters/) instructions.
- Otherwise, see the appyter repo [appyter](https://github.com/maayanLab/appyter/) for more information.

## Overview

The catalog is deployed on Kubernetes in two parts:

- **The platform** ([charts/appyters-platform](../charts/appyters-platform)), deployed once:
  - `appyters-catalog`: the catalog UI. It loads the list of appyters (`/appyters.json`) and the site configuration (`/config.json`, from `catalog.config`) at runtime, so it doesn't need to be rebuilt when appyters change.
  - `appyters-registry`: serves `/appyters.json`. It discovers appyters by their Service label `appyters.maayanlab.cloud/appyter` in every namespace, or in `registry.namespaces`, and lists only appyters with a ready pod.
  - `appyters-orchestrator`: queues the executions the appyters submit and runs each one as a Kubernetes Job in the platform's namespace, using the appyter's own image.
  - `appyters-postgres` and `appyters-postgrest`: user state such as saved notebooks and uploads, served at `/postgrest`.
  - Optional `appyters-keycloak`: user accounts, served at `/auth`. It stores its data in the same Postgres database (schema `keycloak`), so a database dump or restore includes the accounts.
  - Optional `/storage/` routing for links to stored files:
    - `storageProxy` routes it to external S3 storage, such as Ceph RGW: `/storage/<Appyter>/...` (files hosted for the appyters) and `/storage/appyters/...` (uploads, in the appyters' storage) can map to different buckets.
    - `s3` runs a bundled S3 server, for development only.
- **The appyters** ([charts/appyter](../charts/appyter)): one Helm release each, in any namespace.
  - Each appyter is served at `/<name>/` and registers itself with the catalog when it starts.
  - New appyters can be deployed or removed independently, and the catalog picks up the change within `registry.interval` seconds.

Each appyter image is the appyter's own `Dockerfile`, with [compose/catalog.Dockerfile](../compose/catalog.Dockerfile) built on top. That layer adds:
- the catalog's template overrides ([deploy/override](../deploy/override));
- the catalog integration;
- the image's catalog metadata (`static/appyter-catalog.json`), which the registry reads.

### Requirements

- An ingress controller. Traefik is assumed: `/postgrest` and `storageProxy` use Traefik middlewares to rewrite paths. Set `ingress.traefik: false` to use another controller, which then has to strip `/postgrest` itself (`storageProxy` requires Traefik).
- **FUSE for executions:** Jobs mount storage with FUSE by default, so they run privileged with `/dev/fuse` from the host. Set `execution.fuse: false` in the appyter values to copy files in and out instead.
- **ExternalName services for `storageProxy.mode: proxy`:** Traefik must allow them (`providers.kubernetesIngress.allowExternalNameServices=true`). The default, `mode: redirect`, needs nothing.
- `helm`, `kubectl` and `docker`, plus push access to the image registry.

## Configuration

Copy the example values and adjust them. Both files are gitignored, but hold no secrets.

```bash
cp deploy/values/platform.example.yaml deploy/values/platform.yaml
cp deploy/values/appyter.example.yaml deploy/values/appyter.yaml
```

- `deploy/values/platform.yaml`: host, TLS, orchestrator concurrency, and `storageProxy`. See [values.yaml](../charts/appyters-platform/values.yaml) for all options.
- `deploy/values/appyter.yaml`: values shared by every appyter, such as host, TLS, the platform's in-cluster URLs, and the storage secret. See [values.yaml](../charts/appyter/values.yaml) for all options.
- `deploy/values/appyters/<name>.yaml`: committed overrides for a single appyter, such as larger execution resources.

Executions store their output at `APPYTER_DATA_DIR`, an fsspec URI that includes credentials. Keep it in a secret in every namespace that appyters are deployed to:

```bash
kubectl create secret generic -n appyters appyters-data-dir \
  --from-literal=APPYTER_DATA_DIR='s3://appyters-data/#?key=...&secret=...&client_kwargs.endpoint_url=https://...'
```

Each execution receives this URI through its own Secret, which is deleted along with the Job. It never appears in a Job spec.

### Accounts

With `keycloak.enabled`, Keycloak runs at `https://<host>/auth`. Three settings must agree with its realm:
- `catalog.config.keycloak`: the realm and client the catalog signs in with. Appyter pages always use `<their origin>/auth`.
- `postgrest.jwtSecret`: the realm's published signing keys (its JWKS), from `/auth/realms/<realm>/protocol/openid-connect/certs`. Use the key set as published; PostgREST matches tokens to keys by `kid`, which a bare key lacks.
- `postgrest.roleClaimKey`: where tokens carry the database role, as a JSON path (PostgREST 16+), e.g. `$.resource_access["appyter-catalog"].roles[0]`.

The realm's client must also allow the catalog's host in its valid redirect URIs (`https://<host>/*`) and web origins (`https://<host>`).

### Restoring a database

To move users, notebooks, uploads and accounts from a previous deployment, restore a dump of its database:

```bash
# on the previous deployment (read-only)
pg_dump -U appyters -Fc appyters > appyters.dump
# replaces the platform's database, then applies migrations newer than the dump
deploy/appyters.sh db-restore appyters.dump --yes
```

The dump is uploaded to the Postgres pod in checksummed pieces and restored there, so long transfers don't depend on one `kubectl exec` stream. Keycloak migrates restored account data from older Keycloak versions on its next start.

## Deploying

```bash
# The platform: build, push & install/upgrade it
make platform-publish platform-deploy

# Every appyter: build, push & install/upgrade whatever changed
make k8s-deploy

# A single appyter
make appyters/Enrichr_Consensus_Terms/.k8s-deploy
```

The steps can also be run individually with [deploy/appyters.sh](../deploy/appyters.sh) (`build`, `push`, `deploy`, `platform-build`, `platform-push`, `platform-deploy`).

### Environment variables

- `DOCKER_REGISTRY` (default `maayanlab`): where images are pushed and pulled from.
- `NAMESPACE`: the namespace appyters are deployed to.
- `PLATFORM_NAMESPACE`: the platform's namespace. Both default to `appyters`.
- `HELM_ARGS`: extra arguments for every Helm call, for example `HELM_ARGS="--kube-context prod"`.

### Image names and tags

- Appyter images are named `$DOCKER_REGISTRY/appyter-<lowercase name>:<version>`, using the `version` in the appyter's `appyter.json`. Bump the version to release an appyter.
- Platform images are named `$DOCKER_REGISTRY/appyters-<component>:<VERSION>`.

### Deploying an appyter from another namespace or repository

The appyter chart only needs the appyter's image, built with the catalog layer:

```bash
helm upgrade --install appyter-my-appyter charts/appyter -n my-team --create-namespace \
  -f deploy/values/appyter.yaml \
  --set name=My_Appyter --set image.repository=myorg/appyter-my_appyter --set image.tag=0.1.0
```

## Local development (k3d)

[deploy/k3d/dev.sh](../deploy/k3d/dev.sh) runs the same build and deploy steps against a local [k3d](https://k3d.io) cluster. Images are imported into the cluster instead of pushed.

```bash
deploy/k3d/dev.sh up                                  # cluster on :80, with traefik
deploy/k3d/dev.sh platform                            # the platform, with the bundled s3
deploy/k3d/dev.sh appyter Enrichr_Consensus_Terms     # an appyter
deploy/k3d/dev.sh appyter example team-x              # an appyter in another namespace
# => http://appyters.localhost/
```

Set `APPYTER_SRC=/path/to/appyter` to install a local checkout of the appyter library into the images, for developing appyter itself.

## Contributions and validation

1. A pull request adds or changes an appyter in `appyters/`.
2. [validate_merge.yml](../.github/workflows/validate_merge.yml) runs [validate/validate_merge.py](../validate/validate_merge.py), which:
    1. validates `appyter.json` against [schema/appyter-validator.json](../schema/appyter-validator.json) and checks that the other required files are present;
    2. builds the appyter's image the same way as for deployment;
    3. runs the appyter's default example end to end.
3. [kubernetes.yml](../.github/workflows/kubernetes.yml) lints the charts and renders the appyter chart for every appyter.
4. A pull request is merged once validation and a manual review pass. The changed appyters are then deployed with `make k8s-deploy`.

## Docker Compose (legacy)

The previous single-host deployment is still available. [compose/build_compose.py](../compose/build_compose.py) generates a `docker-compose.yml` with a Traefik proxy, postgres/postgrest, an orchestrator that runs executions with Docker, and every appyter. Configuration comes from `.env` (see `.env.example`). Appyter images are built by `deploy/appyters.sh`, which takes `DOCKER_REGISTRY` from the environment rather than from `.env`. If yours isn't `maayanlab`, export it too.

```bash
make deploy                                      # build & run everything
make appyters/example/.deploy app/.deploy        # build & run specific components
make appyters/example/.publish                   # push a specific appyter's image
```
