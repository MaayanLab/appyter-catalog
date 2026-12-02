# syntax=docker/dockerfile:1
ARG UBUNTU_VERSION=26.04
ARG UV_PYTHON_VERSION=3.13

FROM ghcr.io/astral-sh/uv:latest AS uv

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
      # runtime libraries for the headless chrome kaleido uses to export plotly figures
      libnss3 \
      libnspr4 \
      libatk1.0-0t64 \
      libatk-bridge2.0-0t64 \
      libatspi2.0-0t64 \
      libcups2t64 \
      libxcomposite1 \
      libxdamage1 \
      libxext6 \
      libxfixes3 \
      libxrandr2 \
      libx11-6 \
      libxcb1 \
      libxkbcommon0 \
      libgbm1 \
      libpango-1.0-0 \
      libcairo2 \
      libasound2t64 \
      libglib2.0-0t64 \
      fonts-open-sans \
      fonts-liberation \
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
COPY --chown=ubuntu:ubuntu requirements.txt ./
RUN uv pip install --no-cache -r requirements.txt && rm requirements.txt
# kaleido>=1 drives a headless chrome to export plotly figures, the distro chromium is a snap
RUN kaleido_get_chrome

# The appyter library version, installed last so that updating it (only this line) only rebuilds from here;
#  requirements.txt requires the appyter library as well so that the dependencies above are resolved with it
ARG APPYTER_VERSION="appyter[production] @ git+https://github.com/MaayanLab/appyter@d784b766cf865dbef654fd7c3c8d6a0d8f8d3d7e"
RUN uv pip install --no-cache "${APPYTER_VERSION}"

COPY --chown=ubuntu:ubuntu . .

# Appyter runtime
ENV APPYTER_PREFIX="/" \
    APPYTER_HOST="0.0.0.0" \
    APPYTER_PORT="5000" \
    APPYTER_DEBUG="false" \
    APPYTER_IPYNB="researcher_summary_appyter.ipynb" \
    APPYTER_PROFILE="biojupies" \
    APPYTER_EXTRAS="[\"toc\", \"toggle-code\"]" \
    PYTHONPATH="/home/ubuntu/app"
RUN mkdir -p data
EXPOSE 5000
VOLUME /home/ubuntu/app/data

ENTRYPOINT ["/usr/bin/tini", "--"]
CMD ["appyter", "flask-app"]
