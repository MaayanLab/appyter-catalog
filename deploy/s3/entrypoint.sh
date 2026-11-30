#!/bin/sh
# Start RustFS, then ensure the bucket exists and allows anonymous reads of its objects
#  (but not anonymous listing or writing).
#
# Environment:
#  S3_BUCKET      bucket to create (default: storage)
#  S3_ACCESS_KEY  root access key
#  S3_SECRET_KEY  root secret key
# For compatibility with the previous MinIO-based image, MINIO_BUCKET, MINIO_ROOT_USER/MINIO_ACCESS_KEY
#  and MINIO_ROOT_PASSWORD/MINIO_SECRET_KEY are used when the S3_* variables aren't set.
set -eu

# when started as root (e.g. with a bind-mounted /data), make the data writable by the
#  unprivileged rustfs user and continue as that user
if [ "$(id -u)" = "0" ]; then
  for d in /data /logs; do
    mkdir -p "${d}"
    if [ "$(stat -c %U "${d}")" != "rustfs" ]; then
      echo "Fixing ownership of ${d}..."
      chown -R rustfs:rustfs "${d}"
    fi
  done
  exec su-exec rustfs:rustfs "$0" "$@"
fi

S3_BUCKET="${S3_BUCKET:-${MINIO_BUCKET:-storage}}"
S3_ACCESS_KEY="${S3_ACCESS_KEY:-${MINIO_ROOT_USER:-${MINIO_ACCESS_KEY:-}}}"
S3_SECRET_KEY="${S3_SECRET_KEY:-${MINIO_ROOT_PASSWORD:-${MINIO_SECRET_KEY:-}}}"
if [ -z "${S3_ACCESS_KEY}" ] || [ -z "${S3_SECRET_KEY}" ]; then
  echo "S3_ACCESS_KEY and S3_SECRET_KEY are required" >&2
  exit 1
fi

export RUSTFS_VOLUMES="${RUSTFS_VOLUMES:-/data}"
export RUSTFS_ADDRESS="${RUSTFS_ADDRESS:-:9000}"
export RUSTFS_CONSOLE_ENABLE="${RUSTFS_CONSOLE_ENABLE:-true}"
export RUSTFS_CONSOLE_ADDRESS="${RUSTFS_CONSOLE_ADDRESS:-:9001}"
export RUSTFS_ACCESS_KEY="${S3_ACCESS_KEY}"
export RUSTFS_SECRET_KEY="${S3_SECRET_KEY}"
# rc keeps its alias configuration in $HOME
export HOME="${HOME:-/tmp}"
if [ ! -w "${HOME}" ]; then export HOME=/tmp; fi

echo "Starting s3 server..."
/etc/rustfs/entrypoint.sh rustfs &
PID=$!
trap 'kill -TERM ${PID} 2>/dev/null; wait ${PID}; exit $?' TERM INT

cat > /tmp/public-get.json << EOF
{
  "Version": "2012-10-17",
  "Statement": [
    {
      "Action": ["s3:GetObject"],
      "Effect": "Allow",
      "Principal": {"AWS": ["*"]},
      "Resource": ["arn:aws:s3:::${S3_BUCKET}/*"],
      "Sid": ""
    }
  ]
}
EOF

echo "Preparing bucket ${S3_BUCKET}..."
RETRIES=0
until rc alias set appyters-s3 http://127.0.0.1:9000 "${S3_ACCESS_KEY}" "${S3_SECRET_KEY}" >/dev/null \
  && rc bucket create --ignore-existing "appyters-s3/${S3_BUCKET}" >/dev/null \
  && rc bucket anonymous set-json /tmp/public-get.json "appyters-s3/${S3_BUCKET}" >/dev/null
do
  if ! kill -0 ${PID} 2>/dev/null; then
    echo "s3 server exited" >&2
    wait ${PID}
    exit 1
  fi
  RETRIES=$((RETRIES + 1))
  if [ "${RETRIES}" -ge 30 ]; then
    echo "Failed to prepare bucket ${S3_BUCKET}, quitting" >&2
    kill -TERM ${PID}
    exit 1
  fi
  sleep 2
done

echo "Ready."
wait ${PID}
