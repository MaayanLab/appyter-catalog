# syntax=docker/dockerfile:1
FROM nginx
COPY public /usr/share/nginx/html
COPY dist /usr/share/nginx/html
# site configuration (analytics, keycloak, ...) is provided at runtime as json in $CATALOG_CONFIG
#  and served as /config.json, see src/catalog.js
COPY --chmod=755 <<'SH' /docker-entrypoint.d/40-catalog-config.sh
#!/bin/sh
set -e
if [ -n "$CATALOG_CONFIG" ]; then
  printf '%s' "$CATALOG_CONFIG" > /usr/share/nginx/html/config.json
fi
SH
