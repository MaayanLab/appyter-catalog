# syntax=docker/dockerfile:1
ARG UBUNTU_VERSION=26.04
ARG UV_PYTHON_VERSION=3.13

FROM ghcr.io/astral-sh/uv:latest AS uv

# requirements.txt without the appyter library, which is installed last (see below): this stays identical
#  across appyter library updates so they don't reinstall every other dependency
FROM ubuntu:${UBUNTU_VERSION} AS requirements
COPY requirements.txt /
RUN { grep -v '^appyter' /requirements.txt || true; } > /base-requirements.txt

FROM ubuntu:${UBUNTU_VERSION} AS base
ARG DEBIAN_FRONTEND=noninteractive
ENV LANG=C.UTF-8 \
    LC_ALL=C.UTF-8 \
    TZ=Etc/UTC

# Minimal system dependencies; add your own here
RUN set -eux; \
    apt-get update; \
    apt-get install -y --no-install-recommends \
      ca-certificates \
      tini \
      curl \
      git \
      nginx \
      fuse3 \
      libfuse2t64 \
      build-essential \
      cmake \
    ; \
    rm -rf /var/lib/apt/lists/*; \
    # ubuntu images ship an unprivileged `ubuntu` user since 23.04; create it on older releases
    id ubuntu >/dev/null 2>&1 || useradd --create-home --uid 1000 --shell /bin/bash ubuntu; \
    groupadd -f fuse; usermod -aG fuse ubuntu; \
    mkdir -p /var/lib/nginx /var/log/nginx; chmod -R og+rwx /var/lib/nginx /var/log/nginx

# Python (managed by uv, in a venv owned by the unprivileged user)
ARG UV_PYTHON_VERSION
COPY --from=uv /uv /uvx /usr/local/bin/
ENV UV_PYTHON_INSTALL_DIR=/opt/uv/python \
    UV_PYTHON_PREFERENCE=only-managed \
    UV_LINK_MODE=copy \
    UV_COMPILE_BYTECODE=1 \
    VIRTUAL_ENV=/home/ubuntu/.venv \
    PATH=/home/ubuntu/.venv/bin:$PATH
RUN set -eux; \
    uv venv --no-cache --python "${UV_PYTHON_VERSION}" "${VIRTUAL_ENV}"; \
    chown -R ubuntu:ubuntu "${VIRTUAL_ENV}"

# Run everything from here on as the unprivileged `ubuntu` user (uid 1000)
USER ubuntu
WORKDIR /home/ubuntu/app

# Python dependencies
COPY --from=requirements --chown=ubuntu:ubuntu /base-requirements.txt ./
# Multicore-TSNE declares a cmake_minimum_required that cmake 4 no longer supports
RUN CMAKE_POLICY_VERSION_MINIMUM=3.5 uv pip install --no-cache -r base-requirements.txt && rm base-requirements.txt

# The appyter library, installed last so that updating it only rebuilds from here
COPY --chown=ubuntu:ubuntu requirements.txt ./
RUN CMAKE_POLICY_VERSION_MINIMUM=3.5 uv pip install --no-cache -r requirements.txt && rm requirements.txt

COPY --chown=ubuntu:ubuntu . .

# Appyter runtime
ENV APPYTER_PREFIX="/" \
    APPYTER_HOST="0.0.0.0" \
    APPYTER_PORT="5000" \
    APPYTER_DEBUG="false" \
    APPYTER_IPYNB="dimensionality_reduction_visualization.ipynb" \
    APPYTER_PROFILE="biojupies" \
    APPYTER_EXTRAS="[\"toc\", \"hide-code\", \"toggle-code\"]" \
    PYTHONPATH="/home/ubuntu/app"
RUN mkdir -p data
EXPOSE 5000
VOLUME /home/ubuntu/app/data

ENTRYPOINT ["/usr/bin/tini", "--"]
CMD ["appyter", "flask-app"]
