# S3-compatible object storage for the catalog (RustFS, an Apache-2.0 MinIO-compatible server)
#  serves the S3 API on 9000 and the web console on 9001, see entrypoint.sh for configuration
FROM rustfs/rustfs:1.0.5

# the entrypoint fixes ownership of (bind-mounted) data then drops to the rustfs user with su-exec
USER root
RUN apk add --no-cache su-exec
COPY --chmod=755 entrypoint.sh /usr/local/bin/appyters-s3-entrypoint

EXPOSE 9000
EXPOSE 9001
VOLUME /data

ENTRYPOINT [ "/usr/local/bin/appyters-s3-entrypoint" ]
