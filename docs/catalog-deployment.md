# Appyter Catalog Deployment Guide

## Who is this for?
This is meant for deploying the whole catalog (all appyters), not for any single appyter.

For deploying or creating a single appyter,
- If the appyter is in the catalog you can use the [Run Locally](https://appyters.maayanlab.cloud/#/running-appyters/) instructions.
- Otherwise, see the appyter repo [appyter](https://github.com/maayanLab/appyter/) for more information.

## Quick Start

Currently, because this application deals with several independent appyters, we construct Dockerfiles independently for each and facilitate deployment with docker-compose.yml. In the future this can be extended to automatically generating a kubernetes deployment or simply using docker-in-docker, but for now a simple Makefile will do the trick of hosting the docker-compose on a single system.

```bash
# Download the catalog locally
git clone git@github.com:MaayanLab/appyter-catalog.git

# Build+run everything
make deploy

# Build+run specific components
make appyters/example/.deploy app/.deploy

# Publish specific component
make appyters/example/.publish
```

## System Details

The appter-catalog does several things to permit integration of several independent appyters with their own dependencies while permitting various modifications performed at the entire application level.

1. Submit pull request with new appyter added to `appyters` directory.
2. `.github/workflows/validate_merge.yml` instructs github to execute `validate/validate_merge.py`
3. `validate/validate_merge.py` executes, validating the structure of the directory including
    1. Asserting that `appyter.json` is formatted according to the `schema/appyter-validator.json` json-schema validator
    2. Asserting that other relevant files are present
    3. Builds the appyter's own `Dockerfile`, then the catalog image on top of it (`compose/catalog.Dockerfile`) the same way it is done in production, and runs the appyter's default example end to end (`nbconstruct` + `nbexecute`)
4. PR is accepted if and only if the validation and manual review is passed
5. `Makefile` can be used to facilitate the remaining steps
6. Each appyter provides its own `Dockerfile` (created with `cookiecutter gh:maayanlab/server-templates --directory docker-base`), producing a standalone image of the appyter (`appyter-<name>:<version>-base`)
    1. The catalog image (`appyter-<name>:<version>`) is built on top of it with `compose/catalog.Dockerfile`, adding `compose/catalog_helper.py` and the files in `deploy/override`, which are merged with the appyter's own templates at runtime by `appyter-catalog-helper entrypoint`
7. Run `compose/build_appyters.py` to build a unified `appyters.json` file, containing information about each appyter for the `app`
8. Run `cd app && npm i && npm run build` to build the `app` (written in nodejs) with the most recently rendered `appyters.json`
9. Run `compose/build_compose.py` to build a application wide `docker-compose.yml` which includes a unified proxy for serving all apps on one endpoint
10. Run `docker-compose build` to build all Dockerfiles for the `appyters` and the `app`
    1. Variables in `.env` are automatically loaded by `docker-compose`
    2. Each appyter pins its own `appyter` version in its `requirements.txt`; the `appyter-<name>-base` services (in the `base` profile, never started) build the appyter's own image which the catalog image is built from
    3. A `postgres` database is used through `postgrest` for `app` state.
        1. `postgres/migrations` contains the `postgres` schema of that database, which are applied at database initialization in `postgres/Dockerfile`
11. Run `docker-compose up -d` to start all docker containers in the application.
    1. Variables in `.env` are automatically loaded by `docker-compose`
    2. `maayanlab/proxy` is used to proxy different paths to the respective containers and set up `https` with `letsencrypt`
    3. `postgrest` exposes `postgres` tables, views, and functions on the `api` schema with the `guest` role over HTTP at `/postgrest`
    4. `app` facilitates showing all `appyters` and navigating users to the mount location of the actual `appyter` container.
    5. `data/<container_name>` contains all application data split up by container mounted from the host.
