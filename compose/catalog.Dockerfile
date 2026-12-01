# syntax=docker/dockerfile:1
# Catalog integration layer, built on top of an appyter's own (standalone) image:
#  docker build -f compose/catalog.Dockerfile --build-arg BASE=<appyter image> .
# adds the catalog helper & template overrides, the catalog runs it with `appyter-catalog-helper entrypoint`
ARG BASE
FROM ${BASE}
# git timestamps for the catalog metadata (static/appyter-catalog.json), see compose/build_appyters.py
ARG CATALOG_CREATION_TIMESTAMP=
ARG CATALOG_UPDATE_TIMESTAMP=

# fusermount needs /etc/mtab to unmount, which docker provides but kubernetes' container runtimes don't
USER root
RUN ln -sf /proc/self/mounts /etc/mtab
USER ubuntu

COPY --chmod=755 compose/catalog_helper.py /usr/local/bin/appyter-catalog-helper
COPY --chown=ubuntu:ubuntu deploy/override/ ./override/
RUN CATALOG_CREATION_TIMESTAMP="${CATALOG_CREATION_TIMESTAMP}" CATALOG_UPDATE_TIMESTAMP="${CATALOG_UPDATE_TIMESTAMP}" \
    appyter-catalog-helper setup
