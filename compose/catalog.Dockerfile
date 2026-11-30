# syntax=docker/dockerfile:1
# Catalog integration layer, built on top of an appyter's own (standalone) image:
#  docker build -f compose/catalog.Dockerfile --build-arg BASE=<appyter image> .
# adds the catalog helper & template overrides, the catalog runs it with `appyter-catalog-helper entrypoint`
ARG BASE
FROM ${BASE}

COPY --chmod=755 compose/catalog_helper.py /usr/local/bin/appyter-catalog-helper
COPY --chown=ubuntu:ubuntu deploy/override/ ./override/
RUN appyter-catalog-helper setup
